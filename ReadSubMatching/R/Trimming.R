#' Extract Trimming Points via Best Predictions
#'
#' This function extracts the trimming positions for each read. The trimming
#' positions are based on the best barcode prediction of the prefix and the
#' suffix. The trimming start will be the last prefix position and trimming end
#' will be the first of the suffix position. This results in a slightly
#' irritating substring relation: trim <- substr( x, end, start )
#'
#' @export
#' @importFrom data.table fifelse
#' @author Johannes Schwerdt
#' @param predictPrefixDT data.table of the Replexer prediction for the prefix
#' @param predictSuffixDT data.table of the Replexer prediction for the suffix
#' @return joined table with added trimming positions in end to start
extractTrimPointsBest <- function( predictPrefixDT, predictSuffixDT ) {

  prefixTable <- subsettingBestPrediction( predictPrefixDT )
  suffixTable <- subsettingBestPrediction( predictSuffixDT )

  return( suffixTable[ prefixTable, on = .(id),
                       .( id = i.id, component = i.component, end = i.end,
                          start = data.table::fifelse( is.na(start), Inf, start ) ) ] )

}

#' Extract Trimming Points via Last Predictions
#'
#' This function extracts the trimming positions for each read. The trimming
#' positions are based on the inner-most barcode prediction of the prefix and
#' the suffix. The trimming start will be the last prefix position and trimming
#' end will be the first of the suffix position. This results in a slightly
#' irritating substring relation: trim <- substr( x, end, start )
#'
#' @export
#' @importFrom data.table fifelse
#' @author Johannes Schwerdt
#' @param predictPrefixDT data.table of the Replexer prediction for the prefix
#' @param predictSuffixDT data.table of the Replexer prediction for the suffix
#' @return joined table with added trimming positions in end to start
extractTrimPointsLast <- function( predictPrefixDT, predictSuffixDT ) {

  prefixTable <- subsettingLastPrediction( predictPrefixDT )
  suffixTable <- subsettingLastPrediction( predictSuffixDT )

  return( suffixTable[ prefixTable, on = .(id),
                       .( id = i.id, component = i.component, end = i.end,
                          start = data.table::fifelse( is.na(start), Inf, start ) ) ] )

}

#' Extract Trimming Points via Last Predictions (BOTH-ENDs)
#'
#' This function extracts the trimming positions for each read. The trimming
#' positions are based on the inner-most barcode prediction of the prefix and
#' the suffix. Further, these inner-most barcode pair must contain the same
#' predicted barcode. The trimming start will be the last prefix position and
#' trimming end will be the first of the suffix position. This results in a
#' slightly irritating substring relation: trim <- substr( x, end, start )
#'
#' @export
#' @importFrom data.table fifelse
#' @author Johannes Schwerdt
#' @param predictPrefixDT data.table of the Replexer prediction for the prefix
#' @param predictSuffixDT data.table of the Replexer prediction for the suffix
#' @return joined table with added trimming positions in end to start
extractTrimPointsLastStrong <- function( predictPrefixDT, predictSuffixDT ) {

  prefixTable <- subsettingLastPrediction( predictPrefixDT )
  suffixTable <- subsettingLastPrediction( predictSuffixDT )

  return( suffixTable[ prefixTable, on = .( id, component ), nomatch = 0,
                       .( id = i.id, component = i.component, end = i.end, start = start ) ] )

}
