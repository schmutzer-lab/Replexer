#' Read Query Table (e.g. Barcodes)
#'
#' This function reads all query strings that are stored in \code{queryFilePath}.
#' Here, these queries are so-called barcodes. Each barcode has a unique sequence
#' with a component name that will be used as its identifier.
#'
#' @export
#' @importFrom rlang abort
#' @importFrom data.table fread
#' @author Johannes Schwerdt
#' @param queryFilePath path to the query table
#' @return data.frame with entries:
#' \describe{
#'   \item{component}{name as identifier}
#'   \item{forwardseq}{sequence information in forward orientation}
#'   \item{reverseseq}{sequence information in reverse orientation}
#' }
queryReadTable <- function( queryFilePath ) {

  if( !file.exists( queryFilePath ) )
  { rlang::abort( message = "Query file not found.", class = "file_missing" ) }

  dt <- data.table::fread( queryFilePath, header = TRUE, sep = "\t" )
  required <- c( "#component", "forward_sequence", "reverse_sequence" )
  missing  <- setdiff( required, colnames(dt) )

  if( length(missing) > 0 )
  { rlang::abort( message = "Query file not correctly formed.", class = "invalid_format" ) }

  return( data.frame( component = dt$`#component`,
                      forwardseq = dt$forward_sequence,
                      reverseseq = dt$reverse_sequence,
                      stringsAsFactors = FALSE ) )

}

#' Get Pairwise Distances of Queries (e.g. Barcodes)
#'
#' This function returns the pairwise distance matrix of the provided
#' \code{queries} according to the Needleman-Wunsch algorithm. Identification of
#' \code{queries} should work best if all entries are equidistant. The higher the
#' similarity between entries, the higher the chance of misclassified data later
#' on.
#'
#' @export
#' @importFrom rlang abort
#' @importFrom edlibR align
#' @author Johannes Schwerdt
#' @param queries data.frame storing an entry \code{sequence}
#' @return distanceMatrix matrix between all pairs of \code{sequence}
queryPairwiseDistances <- function( queries ) {

  if( !is.data.frame( queries ) )
  { rlang::abort( "Input must be a data.frame", class = "invalid_format" ) }
  if( !"sequence" %in% colnames( queries ) )
  { rlang::abort("Input must have a 'sequence' column", class = "invalid_format") }
  if( any( is.na( queries$sequence ) ) )
  { rlang::abort( "Column 'sequence' contains NA values", class = "invalid_format" ) }
  if( any( nchar( queries$sequence ) == 0 ) )
  { rlang::abort("Column 'sequence' contains empty sequences", class = "invalid_format") }

  n <- nrow( queries )
  distances <- matrix( NA, nrow = n, ncol = n )

  for( i in 1:n ) {
    for( j in 1:n ) {

      distances[ i, j ] <- edlibR::align( query  = queries$sequence[i],
                                          target = queries$sequence[j],
                                          mode   = "NW" )$editDistance

    }
  }

  return( distances )

}

#' Get Plausible Threshold for Query Detection
#'
#' This function returns a plausible threshold for subsequent query detection.
#' The value is defined as the minimal edit distance between \code{queries}
#' (minus one). A classifier based on the edit distance cannot reasonable
#' discriminate between queries above that value.
#'
#' @export
#' @author Johannes Schwerdt
#' @param queries data.frame storing an entry \code{sequence}
#' @return plausible threshold for query detection
#' @seealso [queryPairwiseDistances()]
queryGetPlausibleThreshold <- function( queries ) {

  distanceMatrix <- queryPairwiseDistances( queries )
  distances <- c( distanceMatrix[ upper.tri( distanceMatrix ) ],
                  distanceMatrix[ lower.tri( distanceMatrix ) ] )

  return( max( 0, min( distances, na.rm = TRUE ) - 1 ) )

}
