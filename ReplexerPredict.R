library('logger')
library('ShortRead')
library('Biostrings')
library('devtools')
load_all( "./ReadSubMatching" )

wrkDir <- "./Example/"
maximalPrefixLength <- 175L
minimalReadLength <- 175L
chunkSize <- 5e5L
threshold <- NA

############
# BarCodes #
############
barCodes <- queryReadTable( paste0( wrkDir, "ont_barcodes_NBD114_96.txt" ) )
barCodes$forwardseq <- paste0( "AAGGTTAA", barCodes$forwardseq, "CAGCACCT" )
barCodes$reverseseq <- reverse( paste0( "GGTGCTG", barCodes$reverseseq, "TTAACCTTAGCAAT" ) )
barCodes$sequence <- barCodes$forwardseq

threshold <- if( is.na( threshold ) ) queryGetPlausibleThreshold( barCodes ) else threshold
log_info( " ... reading and processing queries done ... " )

#########
# FASTQ #
#########
listOfFiles <- list.files( wrkDir, pattern = "\\.fastq$", full.names = TRUE )
log_info( " ... matching started ... " )

for( file in listOfFiles ) {
  
  fileName <- basename( file )
  outfilePaths <- outputInitializeFiles( file, barCodes )

  idx <- 0L
  stream <- FastqStreamer( file, n = chunkSize )
  
  repeat {
    
    # (1) read FASTQ in chunks
    fq <- yield( stream )
    if( length(fq) == 0 ) break
    log_info( " ... reading chunk done ... " )
    
    # (2) filter entries in FASTQ for length
    preFiler <- length(fq)
    fq <- fq[ width( sread(fq) ) >= minimalReadLength ]
    log_info( paste0( " ... removed ", preFiler - length(fq)," reads because of low length ... " ) )
    
    # (3) parse FASTQ into data structure
    chunk <- list( id = id(fq), sequence = sread(fq), qual = quality(fq) )
    log_info( paste0( " ... parsed chunk into data structure ... " ) )
    
    # (4)  replexing for prefix & suffix matching
    preMultiplexed <- matchingPrefixMode( chunk, barCodes, maximalPrefixLength, threshold )
    log_info( paste0( " ... forward replexing for chunk done ... " ) )
    
    sufMultiplexed <- matchingSuffixMode( chunk, barCodes, maximalPrefixLength, threshold )
    log_info( paste0( " ... reverse replexing for chunk done ... " ) )
    
    # (5) trimming and partitioning of reads
    trimPoints <- extractTrimPointsLast( preMultiplexed, sufMultiplexed )
    #trimPoints <- extractTrimPointsLastStrong( preMultiplexed, sufMultiplexed )
    
    for( comp in unique( trimPoints$component ) ) {
     
      subIdx <- which( id(fq) %in% trimPoints[ component == comp, id ] )
      if( length( subIdx ) == 0 ) next
      
      correctlyOrdered <- trimPoints[ match( id( fq[ subIdx ] ), trimPoints$id ) ]
      readStart <- correctlyOrdered$end
      readStart[ !is.finite( readStart ) ] <- 1
      readEnd <- correctlyOrdered$start
      readEnd[ !is.finite( readEnd ) ] <- width( sread( fq[ subIdx ]) )[ !is.finite( readEnd ) ]
      readEnd <- pmax( readStart, readEnd )
      
      trimmedFastq <- narrow( fq[ subIdx ], start = readStart, end = readEnd )
      writeFastq( trimmedFastq, outfilePaths[[ comp ]], mode = "a", compress = FALSE )

    }
    log_info( paste0( " ... partitioning and trimming for chunk done ... " ) )
    
    # (6) store results and continue
    idx <- idx + 1L
    n <- length( chunk$id )
    log_info( paste0( " ... chunk ", idx, " with ", n, " reads processed ... " ) )

  }
  close( stream )
  log_info( paste0( " ... matching for ", fileName, " done ... " ) )

}