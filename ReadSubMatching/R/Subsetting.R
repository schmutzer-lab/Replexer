#' Subsetting for Best Predictions
#'
#' This function extracts the best prediction from \code{predicted} in respected
#' to multiple matching candidates (e.g. barcodes). The best prediction has the
#' lowest editDistance under all candidate options considered.
#'
#' @export
#' @importFrom rlang abort
#' @importFrom data.table setorder
#' @author Johannes Schwerdt
#' @param predicted result data.table of the Replexer
#' @return subset of predictions with best editDistance
subsettingBestPrediction <- function( predicted ) {

  # (0) check input
  if( !data.table::is.data.table( predicted ) )
  { rlang::abort( "Input must be a data.table", class = "invalid_format" ) }
  if( !"id" %in% colnames( predicted ) )
  { rlang::abort( "Input must contain column 'id'", class = "invalid_format" ) }
  if( !"end" %in% colnames( predicted ) )
  { rlang::abort( "Input must contain column 'end'", class = "invalid_format" ) }
  if( !"editDistance" %in% colnames( predicted ) )
  { rlang::abort("Input must contain column 'editDistance'", class = "invalid_format") }

  # (1) return best
  data.table::setorder( predicted, id, editDistance, -end )
  return( predicted[ !duplicated(id) ] )

}

#' Subsetting Predictions of Last-Position
#'
#' This function extracts predictions with the last position from \code{predicted}
#' in respected to multiple matching candidates (e.g. barcodes). Within each
#' candidate the best option is reported intrinsically. Across candidates, this
#' functions chooses the last position. The last position represents the
#' 'inner-most' barcode which should be the correct one in context of the
#' biochemical background.
#'
#' @export
#' @importFrom rlang abort
#' @importFrom data.table setorder
#' @author Johannes Schwerdt
#' @param predicted result data.table of the Replexer
#' @return subset of predictions with last-positions
subsettingLastPrediction <- function( predicted ) {

  # (0) check input
  if( !data.table::is.data.table( predicted ) )
  { rlang::abort( "Input must be a data.table", class = "invalid_format" ) }
  if( !"id" %in% colnames( predicted ) )
  { rlang::abort( "Input must contain column 'id'", class = "invalid_format" ) }
  if( !"end" %in% colnames( predicted ) )
  { rlang::abort( "Input must contain column 'end'", class = "invalid_format" ) }

  # (1) return last
  data.table::setorder( predicted, id, -end )
  return( predicted[ !duplicated(id) ] )

}
