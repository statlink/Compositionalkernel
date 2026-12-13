## internal: force a real copy of numeric data before passing it to C++ code
## that may modify its arguments in place (e.g. kernreg), so that the caller's
## objects (e.g. columns of a data frame such as iris) are never altered
.dupl <- function(a) {
  if ( is.data.frame(a) ) {
    a[] <- lapply(a, function(v) if ( is.numeric(v) ) v + 0 else v)
    a
  } else if ( is.numeric(a) ) {
    a + 0
  } else a
}
