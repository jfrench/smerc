#' Determine zones for flexibly shaped spatial scan test
#'
#' \code{flex.zones} determines the unique zones to consider
#' for the flexibly shaped spatial scan test of Tango and
#' Takahashi (2005).  The algorithm uses a breadth-first
#' search to find all subgraphs connected to each vertex
#' (region) in the data set of size \eqn{k} or less.
#'
#' @inheritParams flex.test
#' @inheritParams rflex.zones
#' @return Returns a list of zones to consider for
#'   clustering.  Each element of the list contains a vector
#'   with the location ids of the regions in that zone.
#' @author Joshua French
#' @export
#' @references Tango, T., & Takahashi, K. (2005). A flexibly
#'   shaped spatial scan statistic for detecting clusters.
#'   International journal of health geographics, 4(1), 11.
#' @examples
#' data(nydf)
#' data(nyw)
#' coords <- cbind(nydf$x, nydf$y)
#' zones <- flex.zones(coords, w = nyw, k = 3)
#' \dontrun{
#' # see what happens when verbose = TRUE
#' zones <- flex.zones(coords, w = nyw, k = 3, verbose = TRUE)
#' }
flex.zones <- function(coords, w, k = 10, longlat = FALSE,
                       cl = NULL, loop = FALSE,
                       verbose = FALSE, pfreq = 1) {
  nn <- knn(coords = coords, longlat = longlat, k = k)
  N <- nrow(coords)

  if (!loop) {
    if (verbose) {
      message("constructing connected subgraphs:")
      czones <- unlist(
        pbapply::pblapply(seq_len(N), function(i) {
          scsg2(nn, w, idx = i)
        }, cl = cl),
        use.names = FALSE, recursive = FALSE
      )
      return(czones[distinct(czones)])
    } else {
      return(scsg2(nn, w))
    }
  } else {
    czones <- list()
    czones_id <- character(0)

    for (i in seq_len(N)) {
      if (verbose) {
        if ((i %% pfreq) == 0) {
          message(
            i, "/", N, ". Starting region ", i,
            " at ", Sys.time(), "."
          )
        }
      }

      # zones for region i
      izones <- scsg2(nn, w, idx = i)

      # determine unique ids for izones
      izones_id <- vapply(izones, function(xi) {
        paste(sort.int(xi), collapse = ",")
      }, character(1))

      # identify zones not previously encountered
      keep <- !(izones_id %in% czones_id) &
        !duplicated(izones_id)

      # retain new zones and their identifiers
      czones <- combine.zones(czones, izones[keep])
      czones_id <- c(czones_id, izones_id[keep])
    }
    return(czones)
  }
}
