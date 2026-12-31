skip_if_not_installed("tibble")
library(survival)
library(drgee)

set.seed(1)
n <- 200
id <- rep(seq_len(n / 4), each = 4)
u <- rep(rnorm(n / 4), each = 4)
Z <- rnorm(n) + u
X <- rbinom(n, 1, plogis(Z))
Y <- X + Z + u + rnorm(n)
time <- rexp(n, exp(-1 + 0.5 * X + 0.5 * Z + 0.5 * u))
C <- rexp(n, 0.2)
dd <- data.frame(id, X, Z, Y, U = pmin(time, C), D = as.numeric(time < C))

fits <- list(
  glm = \(d) standardize_glm(Y ~ X * Z,
    data = d, values = list(X = 0:1)
  ),
  glm_cluster = \(d) standardize_glm(Y ~ X * Z,
    data = d, values = list(X = 0:1), clusterid = "id"
  ),
  gee = \(d) standardize_gee(Y ~ X * Z,
    data = d, values = list(X = 0:1), clusterid = "id"
  ),
  coxph = \(d) standardize_coxph(Surv(U, D) ~ X + Z,
    data = d, values = list(X = 0:1), times = c(1, 2)
  ),
  coxph_cluster = \(d) standardize_coxph(Surv(U, D) ~ X + Z,
    data = d, values = list(X = 0:1), times = c(1, 2), clusterid = "id"
  ),
  rmean = \(d) standardize_coxph(Surv(U, D) ~ X + Z,
    data = d, values = list(X = 0:1), times = 2, measure = "rmean"
  ),
  parfrailty = \(d) standardize_parfrailty(Surv(U, D) ~ X + Z,
    data = d, values = list(X = 0:1), times = c(1, 2), clusterid = "id"
  )
)
for (nm in names(fits)) {
  test_that(paste("tibbles and data.tables give the data frame results:", nm), {
    ref <- tidy(fits[[nm]](dd))
    expect_equal(tidy(fits[[nm]](tibble::as_tibble(dd))), ref)
    expect_equal(tidy(fits[[nm]](data.table::as.data.table(dd))), ref)
  })
}
