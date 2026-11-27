utils::globalVariables( c( ":=", "id", "group", "component", "editDistance",
                           "idx", ".", "end", "start",  "i.editDistance",
                           "i.id", "i.component", "i.end" ) )

#' Exact Substring Matching
#'
#' This function matches a set of Strings (e.g. barcodes) from \code{queryDF}
#' against a set of Strings (e.g. reads, genomes, etc.) from \code{targetList}.
#'
#' @export
#' @importFrom Biostrings vmatchPattern
#' @importFrom Biostrings DNAString
#' @importFrom data.table rbindlist
#' @importFrom data.table data.table
#' @importFrom data.table as.data.table
#' @author Johannes Schwerdt
#' @param targetList named list with entries for \code{id} and \code{sequence}
#' @param queryDF data.frame with columns \code{component} and \code{sequence}
#' @return data.table of all exact matches as
#' \describe{
#'   \item{id}{identifier in targetList}
#'   \item{component}{identifier in queryDF}
#'   \item{end}{end position of match in targetList}
#'   \item{editDistance}{all zeros as perfect matches}
#' }
matchingSubStringExact <- function( targetList, queryDF ) {

  idx <- 0L
  results <- list()

  # (1) do the work
  for( query in seq_len( nrow( queryDF ) ) ) {

    # (i) exact matching
    exactMatches <- data.table::as.data.table(
                      Biostrings::vmatchPattern(
                        Biostrings::DNAString( queryDF$sequence[ query ] ),
                        targetList$sequence, max.mismatch = 0L )
                    )

    # (ii) existing matches
    if( nrow( exactMatches ) > 0L ) {

      idx <- idx + 1L
      exactMatches[, id := names( targetList$sequence )[ group ] ]
      exactMatches[, c( "start", "width", "group", "group_name" ) := NULL ]
      exactMatches[, component := queryDF$component[ query ] ]
      exactMatches[, editDistance := 0L ]
      results[[ idx ]] <- exactMatches

    }

  }

  # (2) return results
  if( idx == 0L ) {

    return( data.table::data.table( end = integer(), id = character(),
                                    component = character(), editDistance = integer() ) )

  } else {

    return( data.table::rbindlist( results ) )

  }

}

#' Approximate Substring Matching
#'
#' This function matches a set of Strings (e.g. barcodes) from \code{queryDF}
#' against a set of Strings (e.g. reads, genomes, etc.) from \code{targetDT}.
#' A constrained semi-global alignment approach is used for the approximate
#' matching. The maximal edit distance can be adjusted via \code{maxMismatch}.
#'
#' @export
#' @importFrom edlibR align
#' @importFrom data.table rbindlist
#' @importFrom data.table data.table
#' @author Johannes Schwerdt
#' @param targetDT data.table with columns \code{id} and \code{sequence}
#' @param queryDF data.frame with columns \code{component} and \code{sequence}
#' @param maxMismatch maximum number of mismatches that are considered to be acceptable
#' @return data.table of all approximate matches as
#' \describe{
#'   \item{id}{identifier in targetDT}
#'   \item{component}{identifier in queryDF}
#'   \item{end}{end position of match in targetDT}
#'   \item{editDistance}{edit distance of the approximate match}
#' }
matchingSubStringApproximate <- function( targetDT, queryDF, maxMismatch = 7L ) {

  idx <- 0L
  results <- list()

  # (1) do the work
  for( query in seq_len( nrow( queryDF ) ) ) {
    for( target in seq_along( targetDT$sequence ) ) {

      # (i) approximate matching
      alignment <- edlibR::align( query = queryDF$sequence[ query ],
                                  target = targetDT$sequence[ target ],
                                  mode = "HW", k = maxMismatch )

      # (ii) matches within maxMismatch bound
      if( alignment$editDistance != -1 ) {
        for( location in alignment$locations ) {

          idx <- idx + 1L
          results[[ idx ]] <- data.table::data.table(
                                end          = location[2] + 1L,
                                id           = targetDT$id[ target ],
                                component    = queryDF$component[ query ],
                                editDistance = alignment$editDistance )

        }
      }

    }
  }

  # (2) return results
  if( idx == 0L ) {

    return( data.table::data.table( end = integer(), id = character(),
                                    component = character(), editDistance = integer() ) )

  } else {

    return( data.table::rbindlist( results ) )

  }

}

#' Wrapper for Parallel Approximate Substring Matching
#'
#' This function is a wrapper function for \code{matchingSubStringApproximate}.
#' Please take a look into the documentation of that function. This wrapper
#' simply starts the function in parallel.
#'
#' @export
#' @importFrom foreach %dopar%
#' @importFrom foreach foreach
#' @importFrom parallel detectCores
#' @importFrom parallel makeCluster
#' @importFrom parallel stopCluster
#' @importFrom data.table rbindlist
#' @importFrom doParallel registerDoParallel
#' @author Johannes Schwerdt
#' @param targetDT data.table with columns \code{id} and \code{sequence}
#' @param queryDF data.frame with columns \code{component} and \code{sequence}
#' @param maxMismatch maximum number of allowed mismatches
#' @param batchSize batch size used for chunking data sets to compute in parallel
#' @param coresSize number of cores used for parallel computing
#' @param preschedule boolean to indicate if prescheduling should be applied
#' @return data.table of all approximate matches as
#' \describe{
#'   \item{id}{identifier in targetDT}
#'   \item{component}{identifier in queryDF}
#'   \item{end}{end position of match in targetDT}
#'   \item{editDistance}{edit distance of the approximate match}
#' }
#' @seealso [matchingSubStringApproximate()]
matchingSubStringApproximateParallel <- function( targetDT, queryDF, maxMismatch = 7L,
                                                  batchSize = 1000L, coresSize = 20L,
                                                  preschedule = TRUE ) {

  n <- nrow( targetDT )
  if( n > 0L ) {

    # (i) calculate plausible core size
    cores <- min( n, coresSize, parallel::detectCores() - 1L )
    cores <- max( 1L, cores )

    # (ii) organizational stuff
    cl <- parallel::makeCluster( cores, type = ifelse( Sys.info()["sysname"] == "Windows", "PSOCK", "FORK") )
    doParallel::registerDoParallel(cl)
    on.exit( parallel::stopCluster(cl), add = TRUE )

    # (iii) work
    batchIndex <- lapply( seq( 1, n, by = batchSize ), function(i) i:min( i + batchSize - 1L, n ) )
    res <- foreach::foreach( idx = batchIndex, .combine = c, .packages = "edlibR",
                             .export = "matchingSubStringApproximate",
                             .options.snow = list( preschedule = preschedule ) ) %dopar% {

        return( list( matchingSubStringApproximate(
                          targetDT    = targetDT[ idx, , drop = FALSE ],
                          queryDF     = queryDF,
                          maxMismatch = maxMismatch ) ) )

    }

    return( data.table::rbindlist( res ) )

  } else {

    # edge-case for empty input
    return( data.table::data.table( end = integer(), id = character(),
                                    component = character(), editDistance = integer() ) )

  }

}

#' Matching Substrings Heuristically (e.g. BarCode Localization)
#'
#' This function matches a set of Strings (e.g. barcodes) from \code{queryDF}
#' against a set of Strings (e.g. reads, genomes, etc.) from \code{targetList}.
#' Matching will be restricted to be within the first \code{maxReadLength}
#' positions in \code{targetList}. The maximal allowed edit distance of a match
#' can be adjusted via \code{maxMismatch}. In addition, a speed-up heuristic is
#' applied which sacrifices correctness over performance. This function builds
#' upon \code{matchingSubStringExact}, \code{matchingSubStringApproximate} and
#' its parallel modification. Please take a look into the specific documentation.
#'
#' @export
#' @importFrom data.table data.table
#' @importFrom data.table rbindlist
#' @importFrom Biostrings subseq
#' @author Johannes Schwerdt
#' @param targetList named list with entries for \code{id} and \code{sequence}
#' @param queryDF data.frame with columns \code{component} and \code{sequence}
#' @param maxReadLength restricted prefix length to be matched in
#' @param maxMismatch maximum number of mismatches that are considered to be acceptable
#' @param batchSize batch size used for chunking targetList to compute in parallel
#' @param coresSize number of cores used for parallel computing
#' @param preschedule Boolean indicating if pre-scheduling will be applied
#' @return data.table of all matches as
#' \describe{
#'   \item{id}{identifier in targetList}
#'   \item{component}{identifier in queryDF}
#'   \item{end}{end position of match in targetList}
#'   \item{editDistance}{edit distance of the match}
#' }
#' @seealso [matchingSubStringExact()], [matchingSubStringApproximate()], [matchingSubStringApproximateParallel]
matchingSubStringHeuristic <- function( targetList, queryDF, maxReadLength = 175L, maxMismatch = 7L,
                                        batchSize = 10000L, coresSize = 10L, preschedule = TRUE ) {

  # (1) trim sequence for the first positions
  targetList$sequence <- Biostrings::subseq( targetList$sequence, start = 1L, width = maxReadLength )
  names( targetList$sequence ) <- targetList$id

  # (2) proceed with matching within the prefixes
  matches <- matchingSubStringExact( targetList, queryDF )
  if( maxMismatch > 0L ) {

    matchedIds <- if( nrow(matches) > 0L ) matches$id else character(0)
    targetIds <- as.character( targetList$id )

    keep <- !targetIds %in% matchedIds
    unMatchedDT <- data.table::data.table( id = targetIds[ keep ],
                        sequence = as.character( targetList$sequence[ keep ] ) )

    approx <- matchingSubStringApproximateParallel( unMatchedDT, queryDF, maxMismatch,
                                                    batchSize, coresSize, preschedule )

    if( nrow( approx ) > 0L )
    { matches <- data.table::rbindlist( list( matches, approx ) ) }

  }

  return( matches )

}

#' Facade for Matching Substrings (in prefix mode)
#'
#' This function is a facade function for \code{matchingSubStringHeuristic}.
#' Please take a look into the documentation of that function. This facade
#' is simply for convenience to start the matching at the prefix side.
#'
#' @export
#' @author Johannes Schwerdt
#' @param targetList named list with entries for \code{id}, \code{forwardseq} and \code{sequence}
#' @param queryDF data.frame with columns \code{component} and \code{sequence}
#' @param maxReadLength restricted prefix length to be matched in
#' @param maxMismatch maximum number of mismatches that are considered to be acceptable
#' @param batchSize batch size used for chunking targetList to compute in parallel
#' @param coresSize number of cores used for parallel computing
#' @param preschedule Boolean indicating if pre-scheduling will be applied
#' @return data.table of all matches as
#' \describe{
#'   \item{id}{identifier in targetDT}
#'   \item{component}{identifier in queryDF}
#'   \item{end}{end position of match in targetList}
#'   \item{editDistance}{edit distance of the match}
#' }
#' @seealso [matchingSubStringExact()], [matchingSubStringApproximate()], [matchingSubStringHeuristic()]
matchingPrefixMode <- function( targetList, queryDF, maxReadLength = 175L, maxMismatch = 7L,
                                batchSize = 10000L, coresSize = 10L, preschedule = TRUE ) {

  # set forwards sequence on 'active' for matching
  queryDF$sequence <- queryDF$forwardseq
  return( matchingSubStringHeuristic( targetList, queryDF, maxReadLength, maxMismatch,
                                      batchSize, coresSize, preschedule ) )

}

#' Facade for Matching Substrings (in suffix mode)
#'
#' This function is a facade function for \code{matchingSubStringHeuristic}.
#' Please take a look into the documentation of that function. This facade
#' is simply for convenience to start the matching at the suffix side.
#'
#' @export
#' @importFrom Biostrings width
#' @importFrom Biostrings reverse
#' @author Johannes Schwerdt
#' @param targetList named list with entries for \code{id}, \code{reverseseq} and \code{sequence}
#' @param queryDF data.frame with columns \code{component} and \code{sequence}
#' @param maxReadLength restricted prefix length to be matched in
#' @param maxMismatch maximum number of mismatches that are considered to be acceptable
#' @param batchSize batch size used for chunking targetList to compute in parallel
#' @param coresSize number of cores used for parallel computing
#' @param preschedule Boolean indicating if pre-scheduling will be applied
#' @return data.table of all matches as
#' \describe{
#'   \item{id}{identifier in targetDT}
#'   \item{component}{identifier in queryDF}
#'   \item{end}{end position of match in targetList}
#'   \item{editDistance}{edit distance of the match}
#' }
#' @seealso [matchingSubStringExact()], [matchingSubStringApproximate()], [matchingSubStringHeuristic()]
matchingSuffixMode <- function( targetList, queryDF, maxReadLength = 175L, maxMismatch = 7L,
                                batchSize = 10000L, coresSize = 10L, preschedule = TRUE ) {

  # (1) set reverse sequence on 'active' for matching AND reverse target sequences
  queryDF$sequence <- queryDF$reverseseq
  targetList$sequence <- Biostrings::reverse( targetList$sequence )
  targeDT <- data.table( id = as.character( targetList$id ),
                         width = Biostrings::width( targetList$sequence ) )

  # (2) do the matching on the 'reversed data'
  matching <- matchingSubStringHeuristic( targetList, queryDF, maxReadLength, maxMismatch,
                                          batchSize, coresSize, preschedule )

  # (3) 'reverse' matching positions
  return( targeDT[ matching, on = "id" ][, start := width - end + 1 ] )

}
