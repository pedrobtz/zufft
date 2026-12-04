# Every number <= lim whose prime factors are all in `primes`, built
# exactly in doubles (all below 2^53).
smooth_numbers <- function(primes, lim) {
  s <- 1
  for (p in primes) {
    acc <- s
    cur <- s
    repeat {
      cur <- cur[cur * p <= lim] * p
      if (!length(cur)) {
        break
      }
      acc <- c(acc, cur)
    }
    s <- acc
  }
  sort(s)
}
