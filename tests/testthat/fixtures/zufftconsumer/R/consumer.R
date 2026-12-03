conv2d <- function(x, k) .Call(zc_conv2d, x, k)
inplace_pair <- function(z) .Call(zc_inplace_pair, z)
contract <- function() .Call(zc_contract)
concurrent <- function(nthreads, reps) {
  .Call(zc_concurrent, as.integer(nthreads), as.integer(reps))
}
api_size <- function() .Call(zc_api_size)
f32 <- function(kind, x, odims, axes, forward = TRUE, fct = 1, nthreads = 1L) {
  dims <- if (is.null(dim(x))) length(x) else dim(x)
  .Call(
    zc_f32,
    match(kind, c("c2c", "r2c", "c2r")) - 1L,
    x,
    as.integer(dims),
    as.integer(odims),
    as.integer(axes),
    as.integer(forward),
    as.double(fct),
    as.integer(nthreads)
  )
}
contract_f32 <- function() .Call(zc_contract_f32)
