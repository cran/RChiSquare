## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE)


## ----basic--------------------------------------------------------------------
set.seed(101)
x <- rnorm(200, mean = 0.25)
res <- RChiSquare::chi_test(x, "pnorm")
res

## ----glance-phat--------------------------------------------------------------
res <- RChiSquare::chi_test(x, "pnorm", phat = c("mean", "sd"), partition = "EP")
summary(res)

## ----glance-p-----------------------------------------------------------------
set.seed(1)
colour <- sample(c("red", "green", "blue"), 150, replace = TRUE, prob = c(.5, .3, .2))
RChiSquare::chi_test(colour, p = c(red = .5, green = .3, blue = .2))

## ----glance-formula-----------------------------------------------------------
RChiSquare::chi_test(mag ~ depth > 300, data = datasets::quakes)

## ----glance-cells-------------------------------------------------------------
res <- RChiSquare::chi_test(x, "pnorm", partition = "EP")
RChiSquare::chi_cells(res, "EP")
RChiSquare::as_htest(res, "EP")

## ----continuous-1d-gof--------------------------------------------------------
set.seed(102)
x <- rnorm(240, mean = 0.35)
res <- RChiSquare::chi_test(
  x, "pnorm", nbins = 7
)
res[, c("statistic", "p.value", "df", "K")]

## ----continuous-1d-custom-----------------------------------------------------
res <- RChiSquare::chi_test(
  x, y = pnorm,
  bins = c(-Inf, -1.5, -0.5, 0.5, 1.5, Inf)
)
res[, c("statistic", "p.value", "df", "K")]

## ----continuous-1d-two--------------------------------------------------------
set.seed(103)
x <- rnorm(180)
y <- rnorm(210, mean = 0.4)
res <- RChiSquare::chi_test(
  x, y, nbins = 7
)
res[, c("statistic", "p.value", "df", "K")]

## ----discrete-1d-gof----------------------------------------------------------
set.seed(104)
x <- rbinom(300, size = 5, prob = 0.4)
RChiSquare::chi_test(x, "pbinom", size = 5, prob = 0.4)

## ----discrete-1d-discoveries--------------------------------------------------
res <- RChiSquare::chi_test(as.numeric(datasets::discoveries), "ppois",
                            phat = "lambda")
summary(res)

## ----discrete-1d-nbinom-------------------------------------------------------
RChiSquare::chi_test(as.numeric(datasets::discoveries), "pnbinom",
                     phat = c("size", "mu"))

## ----discrete-1d-two----------------------------------------------------------
set.seed(105)
x <- rpois(250, lambda = 2)
y <- rpois(270, lambda = 2.5)
res <- RChiSquare::chi_test(
  x, y, type = "discrete"
)
res[c("statistic", "p.value", "df", "K")]

## ----continuous-2d-gof--------------------------------------------------------
set.seed(106)
x2 <- cbind(rnorm(450), rnorm(450, mean = 0.25))
normal2_cdf <- function(z) prod(pnorm(z))
res <- RChiSquare::chi_test(
  x2, y = normal2_cdf, nbins = c(5, 5)
)
res[, c("statistic", "p.value", "df", "K")]

## ----continuous-2d-two--------------------------------------------------------
set.seed(107)
x2 <- cbind(rnorm(350), rnorm(350))
y2 <- cbind(rnorm(380, 0.3), rnorm(380))
res <- RChiSquare::chi_test(
  x2, y2, nbins = c(5, 5)
)
res[, c("statistic", "p.value", "df", "K")]

## ----continuous-2d-custom-----------------------------------------------------
set.seed(1071)
x2 <- cbind(rnorm(350), rnorm(350, mean = 0.25))
res <- RChiSquare::chi_test(
  x2, y = normal2_cdf,
  bins = list(c(-Inf, -1, 0, 1, Inf),
              c(-Inf, -1, 0, 1, Inf))
)
res[, c("statistic", "p.value", "df", "K"), drop = FALSE]

## ----discrete-2d-gof----------------------------------------------------------
set.seed(108)
x2 <- cbind(rpois(500, 2), rpois(500, 3))
pois2_cdf <- function(z) prod(ppois(z, lambda = c(2, 3)))
res <- RChiSquare::chi_test(
  x2, y = pois2_cdf, type = "discrete"
)
res[c("statistic", "p.value", "df", "K")]

## ----discrete-2d-two----------------------------------------------------------
set.seed(109)
x2 <- cbind(rpois(350, 2), rpois(350, 2))
y2 <- cbind(rpois(370, 2.4), rpois(370, 2))
res <- RChiSquare::chi_test(
  x2, y2, type = "discrete"
)
res[c("statistic", "p.value", "df", "K")]

## ----continuous-3d------------------------------------------------------------
set.seed(110)
x3 <- cbind(rnorm(850), rnorm(850), rnorm(850, 0.25))
normal3_cdf <- function(z) prod(pnorm(z))
res <- RChiSquare::chi_test(
  x3, y = normal3_cdf, nbins = c(4, 4, 4)
)
res[, c("statistic", "p.value", "df", "K")]
y3 <- cbind(rnorm(900, 0.3), rnorm(900), rnorm(900))
res <- RChiSquare::chi_test(
  x3, y3, nbins = c(4, 4, 4)
)
res[, c("statistic", "p.value", "df", "K")]

## ----discrete-3d--------------------------------------------------------------
set.seed(111)
x3 <- cbind(rbinom(600, 1, 0.5), rbinom(600, 1, 0.5),
            rbinom(600, 1, 0.5))
bernoulli3_cdf <- function(z) prod(pbinom(z, size = 1, prob = 0.5))
res <- RChiSquare::chi_test(
  x3, y = bernoulli3_cdf, type = "discrete"
)
res[c("statistic", "p.value", "df", "K")]
y3 <- cbind(rbinom(650, 1, 0.65), rbinom(650, 1, 0.5),
            rbinom(650, 1, 0.5))
res <- RChiSquare::chi_test(
  x3, y3, type = "discrete"
)
res[c("statistic", "p.value", "df", "K")]

## ----quakes-------------------------------------------------------------------
quakes <- datasets::quakes
quakes$group <- factor(ifelse(quakes$mag >= median(quakes$mag), "higher", "lower"))
fit <- RChiSquare::chi_test(cbind(long, lat, depth) ~ group, data = quakes,
                            family = "likelihood", nbins = c(4, 4, 4))
fit

## ----quakes-cells-------------------------------------------------------------
cells <- RChiSquare::chi_cells(fit, "EP")
head(cells[order(-cells$contribution), ], 5)

## ----quakes-permutation-------------------------------------------------------
RChiSquare::chi_test(cbind(long, lat, depth) ~ group, data = quakes,
                     family = "likelihood", nbins = c(4, 4, 4),
                     p_method = "permutation", B = 999, seed = 1)

## ----family-permutation-------------------------------------------------------
set.seed(112)
x <- rnorm(60)
y <- rnorm(70, mean = 0.5)
RChiSquare::chi_test(x, y, nbins = 5, family = "likelihood")
RChiSquare::chi_test(x, y, nbins = 5, family = "likelihood",
                     p_method = "permutation", B = 999, seed = 1)

## ----bootstrap----------------------------------------------------------------
RChiSquare::chi_test(as.numeric(datasets::discoveries), "ppois",
                     phat = "lambda", p_method = "bootstrap", B = 199, seed = 1)

## ----power-gof----------------------------------------------------------------
# Known alternative CDF: exact alternative cell probabilities.
RChiSquare::chi_power(function(n) rnorm(n, 0.3), "pnorm",
                      alt_cdf = function(z) pnorm(z, 0.3),
                      n = 100, nbins = c(5, 8))

# Composite null: normal with estimated mean and sd, data from t(4).
RChiSquare::chi_power(function(n) rt(n, 4), "pnorm", phat = c("mean", "sd"),
                      n = 200, nbins = 8, cores = 1, seed = 1)

# Discrete: Poisson with estimated rate, overdispersed data.
RChiSquare::chi_power(function(n) rnbinom(n, size = 5, mu = 2.5), "ppois",
                      phat = "lambda", n = 150, type = "discrete",
                      cores = 1, seed = 1)

# Two dimensions: joint null CDF of a coordinate vector.
RChiSquare::chi_power(function(n) cbind(rnorm(n, 0.2), rnorm(n)),
                      function(z) prod(pnorm(z)),
                      alt_cdf = function(z) prod(pnorm(z, mean = c(0.2, 0))),
                      n = 300, nbins = c(4, 4), cores = 1, seed = 1)

## ----power-two----------------------------------------------------------------
RChiSquare::chi_power(function(n, m) list(x = rnorm(n), y = rnorm(m, 0.3)),
                      n = 150, m = 150, nbins = 7, cores = 1, seed = 1)

RChiSquare::chi_power(function(n, m) list(x = rbinom(n, 4, 0.5),
                                          y = rbinom(m, 4, 0.57)),
                      n = 250, m = 250, type = "discrete",
                      cores = 1, seed = 1)

RChiSquare::chi_power(function(n, m) list(x = cbind(rnorm(n), rnorm(n)),
                                          y = cbind(rnorm(m, 0.3), rnorm(m))),
                      n = 300, m = 300, nbins = c(4, 4),
                      cores = 1, seed = 1)

## ----power-curve--------------------------------------------------------------
RChiSquare::chi_power(function(n, mu) rnorm(n, mu), "pnorm",
                      alt_cdf = function(z, mu) pnorm(z, mu),
                      par1 = c(0, 0.1, 0.2, 0.3, 0.4),
                      n = 150, nbins = 7, cores = 1, seed = 1)

## ----power-bootstrap----------------------------------------------------------
RChiSquare::chi_power(function(n) rnbinom(n, size = 5, mu = 2.5), "ppois",
                      phat = "lambda", n = 150, type = "discrete",
                      method = "simulation", p_method = "bootstrap",
                      B = 100, cores = 1, seed = 1)

## ----sample-size--------------------------------------------------------------
RChiSquare::chi_sample_size(function(n) rnorm(n, 0.3), "pnorm",
                            alt_cdf = function(z) pnorm(z, 0.3),
                            power = 0.8, nbins = 7, partition = "EP",
                            method = "analytic", seed = 1)

## ----sample-size-simulation, eval=FALSE---------------------------------------
# RChiSquare::chi_sample_size(function(n) rnorm(n, 0.3), "pnorm",
#                             alt_cdf = function(z) pnorm(z, 0.3),
#                             power = 0.8, nbins = 7, partition = "EP",
#                             B = 1000, seed = 1)

## ----compare-power------------------------------------------------------------
cmp <- RChiSquare::compare_power(
  RChiSquare::chi_power,
  rxy = function(n) rnorm(n, mean = 0.3),
  y = "pnorm", alt_cdf = function(z) pnorm(z, mean = 0.3),
  n = 150, nbins = 7, B = 500, cores = 1, seed = 1,
  plot = FALSE, verbose = FALSE
)
d <- cmp$plot_data[cmp$plot_data$method %in% c("analytic", "simulation"), ]
d$bins <- factor(d$bins, levels = c("ES", "EP"))
round(xtabs(power ~ bins + method, data = d), 3)

