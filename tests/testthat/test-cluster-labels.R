
test_that("joint covariance is invariant to cluster ID encoding", {
  d <- read.csv(test_path("fixtures", "baseline_data.csv"))
  covariance <- function(ids) {
    d$cl <- ids
    did_impute(d, y="y", i="i", t="t", Ei="Ei", cluster="cl", pretrends=2,
               horizons=c(0,1), minn=0)$V
  }
  expect_equal(covariance(d$i), covariance(sprintf("%05d", d$i)))
  panel <- data.table::CJ(unit=1:6, t=1:3)
  panel$region <- (panel$unit+1L) %/% 2L
  expect_equal(.compute_df_a(panel,c("unit","t"),"region"),3)
})
