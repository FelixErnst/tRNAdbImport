#' @include tRNAdbImport.R
#' @include tRNAdbImport-arguments.R
NULL

#' @name export.fromtRNAdb
#' @aliases export.fromtRNAdb
#' 
#' @title Export information from the tRNA db as file
#' 
#' @description
#' Export tRNA information from the tRNA db based on a search using the provided
#' arguments. Form more information visit
#' \url{https://tdb.bioinf.uni-leipzig.de/docs/}.
#'
#' @param file a file name to save the export to
#' @param filetype Either \code{csv}, \code{tsv}, or \code{json}
#' @param database "trna", "mttrna" for DNA sequences and "trna_rna" and 
#' "mttrna_rna" for RNA sequences
#' @param organism a organism name as a character string 
#' @param organism_synonym_search Treat \code{organism} as potential synonym?
#' Either \code{TRUE} or \code{FALSE}.
#' @param clade organism and strain information as a taxonomy identifier such
#' as \code{Hominidae}.
#' @param ncbi_id Organism and strain information as NCBI Taxonomy ID
#' @param amino_acid a character vector of amino acid 3-letter identifiers 
#' @param anticodon a character vector of anticodon sequences 
#' @param sequence a named (1-15) list of sequences, which are used for the
#' search
#' @param structure a named (1-15) list of structures, which are used for the
#' search. Please use the \code{\(\)} or \code{><} dot bracket annotation.
#' @param reference Other reference identifier, such as GenBank identifiers
#' @param trnadb_id a tRNAdb ID 
#' @param sprinzl_id a mtRNAdb ID 
#' @param dbURL the URL of the tRNA db. This does not need to be changed, but
#' can be if the URL ever changes.
#' @param verbose whether to report verbose information from the httr2 calls
#' 
#' @return a GRanges object containing the information from the tRNA db
#' 
#' @importFrom Biostrings DNAStringSet
#' @importFrom S4Vectors DataFrame metadata metadata<-
#' @importFrom stringr str_detect str_split str_locate_all
#' 
#' @export
#'
#' @examples
#' file <- tempfile()
#' export.fromtRNAdb(file = file,
#'                   organism = "Saccharomyces cerevisiae",
#'                   amino_acid = c("Phe","Ala"))
NULL

#' @rdname export.fromtRNAdb
#' @export
export.fromtRNAdb <- function(file,
                              filetype = c("csv","tsv","json"),
                              database = c("trna", "mttrna", "trna_rna", "mttrna_rna"),
                              organism = "",
                              organism_synonym_search = TRUE,
                              clade = "",
                              ncbi_id = "",
                              amino_acid = c(),
                              anticodon = c(),
                              sequence = list(),
                              structure = list(),
                              reference = "",
                              trnadb_id = c(),
                              sprinzl_id = "",
                              dbURL = TRNA_DB_URL,
                              verbose = FALSE){
  # input check
  if(!.is_a_bool(verbose)){
    stop("'verbose' must be TRUE or FALSE")
  }
  filetype <- match.arg(filetype)
  .checkValueValidity(
    amino_acid, 
    c(Biostrings::AMINO_ACID_CODE[names(Biostrings::AMINO_ACID_CODE) %in% 
                                    unique(Biostrings::GENETIC_CODE)],
      "Pyr",
      "Sec",
      "Ini",
      ""))
  .checkValueValidity(anticodon, c(names(Biostrings::GENETIC_CODE),
                                   ""))
  # assemble arguments
  args <- .assemble_args_for_tRNA_db_search(database = database,
                                            organism = organism,
                                            organism_synonym_search = organism_synonym_search,
                                            clade = clade,
                                            ncbi_id = ncbi_id,
                                            amino_acid = amino_acid,
                                            anticodon = anticodon,
                                            sequence = sequence,
                                            structure = structure,
                                            reference = reference,
                                            trnadb_id  = trnadb_id,
                                            sprinzl_id)
  # get result and return as GRanges
  res <- .export_trna_db(file,
                         dbURL = dbURL,
                         args = c(args, list(filetype = filetype)),
                         verbose = verbose)
  res
}

#' @importFrom rlang inform
#' @importFrom cli cli_progress_bar cli_progress_update cli_progress_done 
#'   cli_text
#' @importFrom fs file_exists dir_exists dir_create file_create path_dir
.export_trna_db <- function(file, dbURL, args, verbose){
  # parse the db URL
  dbURL <- httr2::url_parse(dbURL)
  # get main result and establish session
  res <- .query_trna_db(dbURL, path = "export", args = args, verbose = verbose)
  if(httr2::resp_is_error(res)){
    return(res)
  }
  #
  json <- httr2::resp_body_json(res)
  status <- json$status
  cli::cli_text(paste0("Export initiated.\nJob ID: ",json$job_id))
  # Start wait
  pb <- cli::cli_progress_bar("Status",status = status, type = "custom",
                              format="Waiting for export {cli::pb_spin}")
  cli::cli_progress_update(id = pb)
  req <- res$request
  path <- paste0("export/status/",json$job_id)
  req <- httr2::req_url_path(req, path=path)
  req <- httr2::req_method(req, "GET")
  while(status != "done"){
    res <- tryCatch({
      httr2::req_perform(req, verbosity = .get_verbose(verbose))
    })
    # Check result
    cli::cli_progress_update(id = pb)
    if(httr2::resp_is_error(res)){
      next()
    }
    json <- httr2::resp_body_json(res)
    status <- json$status
  }
  # Complete wait
  cli::cli_progress_done(id = pb)
  path <- paste0(json$download_url,"/",basename(file))
  cli::cli_text(
    "Export file ready at {.url ",
    httr2::url_build(httr2::url_modify(dbURL, path=path)),
    "}. Downloading now..."
  )
  # Download file
  req <- httr2::request(httr2::url_build(httr2::url_modify(dbURL, path=path)))
  req <- httr2::req_progress(req)
  if(!fs::file_exists(file)){
    if(!fs::dir_exists(fs::path_dir(file))){
      fs::dir_create(fs::path_dir(file), recurse=TRUE)
    }
    fs::file_create(file)
  }
  res <- httr2::req_perform(req, path = file)
  cli::cli_text(paste0("Done! {.file ",file,"}"))
  invisible(as.character(res$body))
}
