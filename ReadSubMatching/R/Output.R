#' Initialize Output Files
#'
#' This function creates specific output files that will be used for the subsequent
#' analysis. An input file in \code{filePath} will be analysed for a set of barcodes
#' in \code{barCodes}. A directory with the same name as \code{filePath} will be
#' created. In that directory, files with the same name as \code{filePath} will
#' be created with an additional suffix to indicate the predicted \code{barCode}.
#' In case such a directory already exists, it will be overwritten.
#'
#' @export
#' @importFrom tools file_path_sans_ext
#' @importFrom stats setNames
#' @author Johannes Schwerdt
#' @param filePath input file for subsequent analysis
#' @param barCodes data.frame with column \code{component}
#' @return named list with output paths for result storage
outputInitializeFiles <- function( filePath, barCodes ) {

  # (1) create output directory (clearing if already existing)
  fileName <- basename( filePath )
  outputDir <- file.path( dirname( filePath ), tools::file_path_sans_ext( fileName ) )

  if( dir.exists( outputDir ) ) {

    oldFiles <- list.files( outputDir, full.names = TRUE )
    if( length( oldFiles ) > 0 )
    { file.remove( oldFiles ) }

  } else { dir.create( outputDir ) }

  # (2) initialize output files (using barcode names)
  components <- unique( barCodes$component )
  outfilePaths <- stats::setNames( lapply( components, function( comp ) {
      file.path( outputDir, paste0( fileName, "_", comp, ".fastq" ) )
  } ), components )

  return( outfilePaths )

}
