# Fixed-reference projection for a single query batch spanning multiple feature lists.
# Run at the repository root with flashier 1.0.60, ebnm and a C++14 compiler.
suppressPackageStartupMessages({
    library(Matrix)
    library(flashier)
    library(ebnm)
})

# Compile into the current R session's temporary directory.
if (!is.loaded("masked_sweep")) {
    lib <- tempfile(fileext = .Platform$dynlib.ext)
    flags <- c("-std=c++14", "-shared", "-fPIC", "-O3", "-ffp-contract=fast",
               "-fno-math-errno", "-fopenmp", paste0("-I", shQuote(R.home("include"))))
    status <- system2("g++", c(flags, "code/pipeline/masked_projection.cpp", "-o", shQuote(lib)))
    if (status != 0) stop("Compilation of the masked update functions failed.")
    dyn.load(lib)
}
threads <- as.integer(Sys.getenv("UNION_THREADS", "1"))
stopifnot(threads>=1L, as.character(packageVersion("flashier"))=="1.0.60")
spdot <- function(A,b) .Call("col_dot",A@p,A@i,A@x,as.double(b),threads)
gene_right <- function(a,L,u) .Call("gene_rhs",a$Ft,L,a$mask,a$starts,u,spdot(a$Y,u),threads)
sum_group <- function(a,x) as.vector(rowsum(x,a$gr,reorder=FALSE))
design <- function(Y,F,sd,prior,mask,file) {
    stopifnot(all(mask %in% 0:1), !anyNA(file))
    storage.mode(mask) <- "integer"
    n <- nrow(Y); p <- ncol(Y); k <- ncol(F)
    stopifnot(is(Y,"dgCMatrix"),all(is.finite(Y@x)),all(Y@x>=0),n==length(file),
       nrow(mask)==p,nrow(F)==p,ncol(Y)==nrow(F),is.double(F),all(is.finite(F)),length(sd)==p,all(is.finite(sd)&sd>0),
       all(mask %in% 0:1), all(rowSums(mask)>0),all(colSums(mask)>0),setequal(file,colnames(mask)),
       !anyDuplicated(colnames(mask)),!anyDuplicated(rownames(F)),identical(rownames(F),rownames(mask)),
       identical(names(prior),colnames(F)),length(prior)==k)
    # Reorder only internally. Identical column sets share a Gram matrix.
    file_names <- colnames(mask)
    first <- which(!duplicated(t(mask),MARGIN=1))
    g <- vapply(seq_len(ncol(mask)),function(j)
        which(vapply(first,function(i)all(mask[,i]==mask[,j]),TRUE)),1L)
    mask <- mask[,first,drop=FALSE]
    id <- unname(g[match(file,file_names)])
    ord <- order(id,method="radix"); inv <- order(ord)
    gr <- id[ord]; groups <- unname(split(seq_len(n),gr)); starts <- as.integer(c(0,cumsum(lengths(groups))))
    Y <- Y[ord,,drop=FALSE]
    for(b in seq_along(groups))stopifnot(nnzero(Y[groups[[b]],mask[,b]==0,drop=FALSE])==0)
    tau <- 1/sd^2
    G <- array(0,c(k,k,ncol(mask)))
    for(b in seq_along(groups)) G[,,b] <- crossprod(F,F*(tau*mask[,b]))
    stopifnot(all(sapply(seq_along(groups),function(b)all(diag(G[,,b])>0))))
    pi <- unname(vapply(prior,function(g)g$pi[1],0.0))
    sc <- unname(vapply(prior,function(g)g$scale[2],0.0))
    stopifnot(all(pi>=0&pi<1),all(is.finite(sc)&sc>0),all(vapply(prior,function(g)all(g$shape==1)&all(g$shift==0),TRUE)))
    H <- as.matrix(Y%*%(F*tau))
    counts <- drop(mask%*%lengths(groups))
    stopifnot(sum(counts)>0)
    constant <- -.5*(sum(counts*log(2*base::pi/tau))+sum(tau*colSums(Y^2)))
    list(Y=Y,Yt=t(Y),F=F,Ft=t(F),G=G,H=H,tau=tau,mask=mask,pi=pi,sc=sc,prior=prior,
         sd=sd,groups=groups,gr=gr,starts=starts,ord=ord,inv=inv,n=n,p=p,k=k,
         counts=counts,constant=constant,tol=as.double(n)*p*sqrt(.Machine$double.eps))
}
ridge <- function(a) {
    L <- matrix(0,a$n,a$k)
    Q <- as.matrix(a$Y%*%a$F)
    for (b in seq_along(a$groups)){
        ix <- a$groups[[b]]
        f <- a$F[a$mask[,b]==1,,drop=FALSE]
        L[ix,] <- pmax(Q[ix,,drop=FALSE]%*%solve(crossprod(f)+diag(50,a$k)),0)
    }
    colnames(L) <- colnames(a$F)
    L
}
initial <- function(a,L,batch) {
    x <- list(L=L,u=double(0),v=double(0),v2=double(0))
    stopifnot(is.double(L), all(dim(L)==c(a$n,a$k)),all(is.finite(L)),min(L)>=0)
    if(batch){
        x$u <- x$u2 <- rep(1.,a$n)
        x$v <- gene_right(a,L,x$u)/a$counts
        x$v2 <- x$v^2
    }
    # The starting point has deterministic factors and zero KL terms.
    q <- 0.
    for(b in seq_along(a$groups)){
        ix <- a$groups[[b]]
        Z <- L[ix,,drop=FALSE]
        q <- q+sum(crossprod(Z)*a$G[,,b])-2*sum(Z*a$H[ix,,drop=FALSE])
    }
    if(batch)q <- q-sum(a$tau*a$counts*x$v2)
    x$obj <- a$constant-.5*q
    x
}
batch_eb <- function(fn,x,s) {
    x <- as.double(x); s <- as.double(s)
    stopifnot(all(is.finite(x)),all(is.finite(s)&s>0))
    r <- fn(x=x,s=s,g_init=NULL,fix_g=FALSE,output=flashier:::default.ebnm.output)
    m <- r$posterior$mean; m2 <- r$posterior$second_moment
    stopifnot(all(is.finite(m)),all(is.finite(m2)),any(abs(m)>.Machine$double.eps))
    list(m=m,m2=m2,kl=r$log_likelihood-flashier:::normal.means.loglik(x,s,m,m2),prior=r$fitted_g)
}
sweep_masked <- function(a,x,old=x,beta=0,details=FALSE,proposed=FALSE) {
    batch <- length(x$u)>0
    u <- gv <- yv <- double(0)
    if(batch){
        u <- x$u+beta*(x$u-old$u)
        v <- x$v+beta*(x$v-old$v)
        v2 <- x$v2+beta*(x$v2-old$v2)
        if(proposed)v2 <- pmax(v2,v^2+1e-10)
        gv <- .Call("mask_cross",a$Ft,v*a$tau,a$mask,threads)
        yv <- spdot(a$Yt,v*a$tau)
    }
    # Inputs are always dense, double-precision sufficient statistics or vectors.
    ref <- .Call("masked_sweep",x$L,old$L,as.double(beta),a$H,a$G,a$starts,a$pi,a$sc,
                 u,gv,yv,threads,details)
    z <- list(L=ref[[1]],u=double(0),v=double(0),v2=double(0),kl=ref[[4]])
    if(details)z$L2 <- ref[[5]]
    rss <- ref[[3]]
    if(batch){
        du <- drop(crossprod(a$mask,v2*a$tau))[a$gr]
        bu <- batch_eb(ebnm_point_exponential,ref[[2]]/du,1/sqrt(du))
        z$u <- bu$m;z$u2 <- bu$m2
        h <- gene_right(a,z$L,z$u)
        dv <- drop(a$mask%*%sum_group(a,z$u2))
        bv <- batch_eb(ebnm_point_laplace,h/dv,1/sqrt(a$tau*dv))
        z$v <- bv$m;z$v2 <- bv$m2
        z$g_batch <- list(bu$prior,bv$prior)
        rss <- rss+sum(a$tau*(dv*z$v2-2*h*z$v))
        z$kl <- z$kl+bu$kl+bv$kl
    }
    z$obj <- a$constant-.5*rss+z$kl
    stopifnot(is.finite(z$obj))
    z
}
run_masked <- function(a,init,stage,dest,limit=30000L,interval=250L) {
    tol <- a$tol
    path <- file.path(dest,paste0(stage,'_checkpoint.rds'))
    begin <- proc.time()[3]
    tr <- matrix(NA_real_,limit,6,dimnames=list(NULL,c("iteration","elbo","gain","beta","accepted","elapsed_sec")))
    par <- flashier:::init.beta(flashier:::set.extrapolate.param(list()))
    x <- old <- init; start <- 1L; elapsed <- 0
    if(file.exists(path)){
        snap <- readRDS(path)
        stopifnot(snap$tol==tol,snap$stage==stage,snap$init_obj==init$obj)
        par <- snap$par;x <- snap$x;old <- snap$old;start <- snap$iter+1L
        tr[seq_len(start-1L),] <- snap$trace
        elapsed <- tail(snap$trace[,6],1L)
        rm(snap)
    }
    stopifnot(start<=limit)
    cat(stage,"start",start,"tol",tol,"objective",x$obj,"\n")
    for(it in start:limit){
        beta <- par$beta
        z <- sweep_masked(a,x,old,beta,proposed=TRUE)
        ok <- z$obj-x$obj>=tol
        if(ok)par <- flashier:::accelerate(par) else {
            z <- sweep_masked(a,x)
            par <- flashier:::decelerate(par)
        }
        old <- x; x <- z
        gain <- x$obj-old$obj
        sec <- as.numeric(proc.time()[3]-begin+elapsed)
        tr[it,] <- c(it,x$obj,gain,beta,ok,sec)
        if(it<=5 || it%%25==0 || gain<=tol){
            cat(sprintf("%s %s %d | %.4fs | ELBO %.10e | gain %.8g | beta %.4g | accept %d\n",format(Sys.time(),"%T"),stage,it,sec,x$obj,gain,beta,ok))
            flush.console()
        }
        if(gain<=tol){
            if(gain < -1e-4)stop('ELBO decreased, review fit')
            break
        }
        if(it%%interval==0 || it==limit){
            saveRDS(list(stage=stage,tol=tol,init_obj=init$obj,x=x,old=old,iter=it,par=par,trace=tr[seq_len(it),]),
                    paste0(path,".new"),compress=FALSE)
            stopifnot(file.rename(paste0(path,".new"),path))
        }
    }
    stopifnot(gain<=tol,all(is.finite(x$L)),all(x$L>=0))
    list(state=x,trace=as.data.frame(tr[seq_len(it),,drop=FALSE]),tol=tol,converged=TRUE,init_obj=init$obj)
}
read_csc_binary <- function(dir) {
  dims <- scan(file.path(dir, "dims.txt"), what = numeric(), quiet = TRUE)
  n <- as.integer(dims[1])
  p <- as.integer(dims[2])
  nnz <- as.integer(dims[3])
  stopifnot(length(dims) == 3L, n > 0L, p > 0L, nnz >= 0L)
  ptr <- readBin(file.path(dir, "indptr.bin"), integer(), p + 1L, endian = "little")
  idx <- readBin(file.path(dir, "indices.bin"), integer(), nnz, endian = "little")
  val <- readBin(file.path(dir, "values.bin"), double(), nnz, endian = "little")
  stopifnot(length(ptr) == p + 1L, ptr[1L] == 0L, ptr[p + 1L] == nnz)
  new("dgCMatrix", Dim = c(n, p), p = ptr, i = idx, x = val)
}

# --- doc:masked-fit ---
# coverage.csv stores genes by file. A one denotes a listed RNA feature,
# including features with zero counts across all retained cells of that file.
project_files <- function(study, inputs, reference, dest) {
    if (dir.exists(dest) && length(list.files(dest))) stop("Choose a new fit directory.")
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    md <- read.csv(file.path(inputs, "cells.csv"), check.names = FALSE)
    mask <- as.matrix(read.csv(file.path(inputs, "coverage.csv"), row.names = 1,
                               check.names = FALSE))
    genes <- rownames(mask)
    F <- reference$F[genes, , drop = FALSE]
    sd <- unname(reference$p$train_sd[genes])
    Y <- read_csc_binary(inputs)
    stopifnot(!anyDuplicated(md$cell), !anyNA(md$file), ncol(Y) == nrow(mask),
              identical(genes, rownames(F)), identical(colnames(F), paste0("GP", 1:200)))
    a <- design(Y, F, sd, reference$p$g_L_rescaled, mask, md$file)
    L <- ridge(a)
    for (stage in c("M1", "M2")) {
        x <- initial(a, L, batch = stage == "M2")
        fit <- run_masked(a, x, stage, dest, limit = 30000L, interval = 200L)
        fit$study <- study
        fit$stage <- stage
        fit$cell_id <- md$cell
        fit$genes <- genes
        fit$ord <- a$ord
        fit$observed <- sum(a$counts)
        saveRDS(fit, file.path(dest, paste0(stage, ".rds")), compress = FALSE)
        L <- fit$state$L
    }
    # Restore the input order when returning the M2 reference loadings.
    result <- L[a$inv, , drop = FALSE]
    dimnames(result) <- list(md$cell, colnames(F))
    invisible(result)
}
