dense_from_sparse <- function(x) {
  out <- numeric(x@length)
  if (length(x@pos)) out[x@pos] <- x@value
  out
}

test_that("coercion numeric <-> sparse_numeric works", {
  v <- c(0, 3, 0, -2, 0, 5)
  x <- as(v, "sparse_numeric")
  expect_s4_class(x, "sparse_numeric")
  expect_equal(dense_from_sparse(x), v)
})

test_that("sparse_add matches dense addition", {
  a <- c(0, 3, 0, -2, 0, 5)
  b <- c(1, 0, 4, 0, 0, 2)
  x <- as(a, "sparse_numeric")
  y <- as(b, "sparse_numeric")

  z <- x + y
  expect_equal(dense_from_sparse(z), a + b)
})

test_that("sparse_sub matches dense subtraction", {
  a <- c(0, 3, 0, -2, 0, 5)
  b <- c(1, 0, 4, 0, 0, 2)
  x <- as(a, "sparse_numeric")
  y <- as(b, "sparse_numeric")

  z <- x - y
  expect_equal(dense_from_sparse(z), a - b)
})

test_that("sparse_mult matches elementwise product", {
  a <- c(0, 3, 0, -2, 0, 5)
  b <- c(1, 0, 4, 0, 0, 2)
  x <- as(a, "sparse_numeric")
  y <- as(b, "sparse_numeric")

  z <- x * y
  expect_equal(dense_from_sparse(z), a * b)
})

test_that("sparse_crossprod matches dense dot product", {
  a <- c(0, 3, 0, -2, 0, 5)
  b <- c(1, 0, 4, 0, 0, 2)
  x <- as(a, "sparse_numeric")
  y <- as(b, "sparse_numeric")

  expect_equal(sparse_crossprod(x, y), sum(a * b))
})

test_that("mean and norm match dense versions", {
  v <- c(0, 3, 0, -2, 0, 5)
  x <- as(v, "sparse_numeric")

  expect_equal(mean(x), mean(v))
  expect_equal(norm(x), sqrt(sum(v^2)))
})

test_that("standardize matches scale() on dense", {
  v <- c(0, 3, 0, -2, 0, 5)
  x <- as(v, "sparse_numeric")
  z <- standardize(x)

  expect_equal(
    dense_from_sparse(z),
    as.numeric(scale(v)),
    tolerance = 1e-8
  )
})

test_that("standardize handles all-equal vector", {
  v <- rep(5, 4)
  x <- as(v, "sparse_numeric")
  z <- standardize(x)

  expect_equal(dense_from_sparse(z), rep(0, 4))
})
test_that("show method prints something sensible", {
  x <- as(c(0, 1, 0), "sparse_numeric")
  out <- capture.output(show(x))
  expect_true(any(grepl("sparse_numeric: length = 3", out)))
})

test_that("plot method runs without error", {
  x <- as(c(0, 1, 0, 2), "sparse_numeric")
  y <- as(c(3, 0, 4, 0), "sparse_numeric")
  grDevices::png(tempfile())   # open a throwaway graphics device
  expect_silent(plot(x, y))
  grDevices::dev.off()
})

test_that("empty sparse_numeric behaves correctly", {
  v <- numeric(0)
  x <- as(v, "sparse_numeric")

  expect_equal(x@length, 0L)
  expect_true(is.na(mean(x)))
  expect_equal(norm(x), 0)
  z <- standardize(x)
  expect_s4_class(z, "sparse_numeric")
  expect_equal(z@length, 0L)
})

test_that("all-zero dense vector becomes fully zero sparse", {
  v <- c(0, 0, 0, 0)
  x <- as(v, "sparse_numeric")

  expect_equal(x@length, 4L)
  expect_equal(length(x@pos), 0L)
  expect_equal(length(x@value), 0L)
})

test_that("validity catches bad sparse_numeric objects", {
  ## pos out of bounds
  expect_error(
    new("sparse_numeric",
        value = 1,
        pos = as.integer(5),
        length = as.integer(3)),
    regexp = "within \\[1, length\\]"
  )

  ## pos not strictly increasing
  expect_error(
    new("sparse_numeric",
        value = c(1, 2),
        pos = as.integer(c(2, 2)),
        length = as.integer(4)),
    regexp = "strictly increasing"
  )

  ## value includes zero
  expect_error(
    new("sparse_numeric",
        value = c(1, 0),
        pos = as.integer(c(1, 3)),
        length = as.integer(4)),
    regexp = "must not include zeros"
  )
})

