# Check exports from test_bulk_slam.py with R quadrature and a downstream Beta operation.
# Usage: Rscript check_grandr_posterior.R <STAR output directory> [dispersion-phi]
args <- commandArgs(trailingOnly = TRUE)
d <- args[[1]]
phi <- if (length(args) > 1) as.numeric(args[[2]]) else 0
file <- file.path(d, "SlamQuant.grandslam.tsv")
out <- read.delim(file, check.names = FALSE)
native <- read.delim(file.path(d, "SlamQuant.out"))
bins <- read.delim(file.path(d, "SlamQuant.cB.tsv"))
column <- function(name) out[[grep(paste0(" ", name, "$"), names(out))]]
pmf <- function(k, n, p) {
    if (phi == 0) return(dbinom(k, n, p))
    exp(lchoose(n,k) + lbeta(k+p*phi,n-k+(1-p)*phi) - lbeta(p*phi,(1-p)*phi))
}
for (i in seq_len(nrow(out))) {
    h <- subset(bins, feature_id == out$Gene[i])
    old <- pmf(h$TC, h$nT, .001)
    new <- pmf(h$TC, h$nT, .05)
    ll <- function(x) sum(h$n * log(old*(1-x) + new*x))
    peak <- ll(native$MAP[i])
    density <- Vectorize(function(x) exp(ll(x)-peak))
    z <- integrate(density,0,1)$value
    mean <- integrate(function(x) x*density(x),0,1)$value/z
    sd <- sqrt(integrate(function(x) (x-mean)^2*density(x),0,1)$value/z)
    cdf <- function(x) integrate(density,0,x)$value/z
    stopifnot(abs(mean-column("Mean")[i])<1e-4, abs(sd-native$Sigma[i])<1e-4,
              abs(cdf(column("0.05 quantile")[i])-.05)<5e-4,
              abs(cdf(column("0.95 quantile")[i])-.95)<5e-4)
}
suppressPackageStartupMessages(library(grandR))
g <- ComputeNtrCI(ReadGRAND(file, design="Condition", read.min2=TRUE), CI.size=.90)
lo <- as.matrix(GetTable(g, type="lower"))
hi <- as.matrix(GetTable(g, type="upper"))
stopifnot(length(lo)==nrow(out), all(is.finite(lo)), all(lo<hi), all(hi<=1))
cat("PASS numerical posterior moments and quantiles, grandR", as.character(packageVersion("grandR")),
    "ReadGRAND and ComputeNtrCI\n")
