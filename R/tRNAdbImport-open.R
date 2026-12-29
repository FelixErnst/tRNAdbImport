#' @include tRNAdbImport.R
NULL

#' @name open_tdbID
#' @aliases open_tdbID
#' 
#' @title Open a tRNA db entry in a browser
#' 
#' @description 
#' \code{open.tdbID} is a wrapper for \code{browseURL} and opens a tab for a
#' tRNAdb entry in a browser. Please note, that the tRNAdb server does not show
#' the entry right away without a session ID. open twice upon first use.
#'
#' @param tdbID a tRNA db
#' @param dbURL the URL for the tRNAdb
#' 
#' @return opens a window in a default browser for tRNAdb entry selected
#' 
#' @importFrom utils browseURL
#' @importFrom httr2 url_build url_parse
#'
#' @export
#'
#' @examples
#' if(interactive()){
#'   open_tdbID("tdbD00000785")
#' }
open_tdbID <- function(tdbID, dbURL = TRNA_DB_URL){
  # check input
  if(length(tdbID) != 1L || !is.character(tdbID)){
    rlang::abort("'tdbID' needs to be a single character value.")
  }
  #
  db <- "trna"
  prefix <- "tdb"
  seqtype <- "D"
  if(stringr::str_detect(tdbID,"^m")){
    db <- paste0("mt",db)
    prefix <- paste0("m",prefix)
  }
  if(stringr::str_detect(tdbID,paste0("^",prefix,"R"))){
    seqtype <- "R"
  }
  id <- sub("^0+","",stringr::str_replace(tdbID, paste0(prefix,seqtype),""))
  utils::browseURL(
    httr2::url_build(
      httr2::url_parse(
        paste0(dbURL, "results/",db,"/",id))))
}
