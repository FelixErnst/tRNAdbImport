#' @include tRNAdbImport.R
#' @include tRNAdbImport-arguments.R
NULL

#' @name import.tRNAdb
#' @aliases import.tRNAdb tRNAdb2GFF
#' 
#' @title Importing information from the tRNA db as GRanges object
#' 
#' @description
#' Import tRNA information from the tRNA db based on a search using the provided
#' arguments. Form more information visit
#' \url{https://tdb.bioinf.uni-leipzig.de/docs/}.
#'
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
#' @param input a GRanges object which passes the \code{istRNAdbGRanges} check
#' 
#' @return a \code{GRanges} object containing the information from the tRNA db 
#'   or the \code{httr2_error}
#' 
#' @importFrom Biostrings DNAStringSet
#' @importFrom S4Vectors DataFrame metadata metadata<-
#' @importFrom stringr str_detect str_split str_locate_all
#' 
#' @export
#'
#' @examples
#' import.tRNAdb(organism = "Saccharomyces cerevisiae",
#'               amino_acid = c("Phe","Ala"))
#' import.tRNAdb(trnadb_id = "tdbD00000785")
#' # Retrieves a mitochondrial tRNA only 
#' import.tRNAdb(database = "mttrna",
#'               organism = "Bos taurus",
#'               amino_acid = c("Phe","Ala"))
#' # Retrieves a mitochondrial tRNA based on the ID
#' import.tRNAdb(trnadb_id = "mtdbD00000900")
NULL

#' @rdname import.tRNAdb
#' @export
import.tRNAdb <- function(database = c("trna", "mttrna", "trna_rna", "mttrna_rna"),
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
  res <- .get_trna_db_result(dbURL = dbURL, args = args, verbose = verbose)
  return(.convert_tRNAdb_result_to_GRanges(res))
}

# helper function --------------------------------------------------------------

# convert results from the tRNA db into a GRanges object
.convert_tRNAdb_result_to_GRanges <- function(res){
  # If error return directly
  if(!is(res,"DFrame") && httr2::resp_is_error(res)){
    return(res)
  }
  # convert to DataFrame is not already present
  df <- S4Vectors::DataFrame(res)
  # if empty result return empty GRanges
  if(nrow(df) == 0L){
    return(GenomicRanges::GRanges())
  }
  # 
  names(df$tRNA_seq) <- df$tRNAdb_ID
  names(df$tRNA_str) <- df$tRNAdb_ID
  gr <- GenomicRanges::GRanges(
    seqnames = df$tRNAdb_id,
    ranges = IRanges::IRanges(start = rep(1,nrow(df)),
                              end = df$tRNA_length),
    strand = "*",
    df)
  gr
}

# extracting information from search list --------------------------------------

.get_verbose <- function(verbose){
  if(verbose){
    2L
  } else {
    0L
  }
}

#' @importFrom httr2 request req_method req_body_form req_error req_perform 
#'    url_build
.connect_to_trna_db <- function(url, method, body = list(), verbose){
  req <- httr2::request(httr2::url_build(url))
  req <- httr2::req_method(req, method)
  body$page_size <- 100L
  req <- httr2::req_body_json(req, data = body)
  req <- httr2::req_error(req)
  req <- httr2::req_throttle(req, capacity = 1L, fill_time_s = 1L)
  
  res <- tryCatch({
      httr2::req_perform(req, verbosity = .get_verbose(verbose))
    },
    httr2_failure = function(cnd) {
      print(cnd, backtrace=FALSE)
    },
    httr2_error = function(cnd) {
      print(cnd, backtrace=FALSE)
    })
  res
}

# get main result and establish session
.query_trna_db <- function(dbURL, path, args, verbose){
  method <- TRNA_DB_API_METHODS[stringr::str_detect(path,names(TRNA_DB_API_METHODS))]
  method <- method[order(nchar(names(method)),decreasing = TRUE)][1L]
  dbURL$path <- paste0(dbURL$path, path)
  .connect_to_trna_db(url = dbURL,
                      method = method,
                      body = args,
                      verbose = verbose)
}

.get_trna_db_page_requests <- function(i, req){
  req$body$data$page_offset <- i
  req
}

.get_trna_db_result_page <- function(res) {
  json <- httr2::resp_body_json(res)
  .extract_data_frame_page(json)
}

#' @importFrom httr2 resp_body_html url_parse resp_is_error
#' @importFrom IRanges CharacterList
.get_trna_db_result <- function(args, dbURL, verbose){
  # parse the db URL
  dbURL <- httr2::url_parse(dbURL)
  # get main result and establish session
  res <- .query_trna_db(dbURL, path = "api", args = args, verbose = verbose)
  if(httr2::resp_is_error(res)){
    return(res)
  }
  # number of pages
  pages <- .extract_pages(res)
  # get all pages of results
  if(pages == 0){
    rlang::abort("No results found.",
                 trace = FALSE,
                 use_cli_format = TRUE)
  } else if(pages > 1) {
    page_reqs <- lapply(seq_len(pages-1L), .get_trna_db_page_requests, res$request)
    page_results <- httr2::req_perform_parallel(page_reqs)
    suppressWarnings(df <- lapply(c(list(res),page_results), 
                                  .get_trna_db_result_page))
    df <- do.call(rbind,df)
  } else {
    df <- .get_trna_db_result_page(res)
  }
  # order and return
  df <- df[order(df$tRNAdb_id),]
  df
}

# json parsing -----------------------------------------------------------------

.extract_pages <- function(res){
  json <- httr2::resp_body_json(res)
  json$total_results %/% json$page_size + 
    as.numeric((json$total_results %% json$page_size) > 0)
}

#' @importFrom purrr map_depth
.extract_data_frame_page <- function(json){
  
  id <- lapply(json$results,"[[",
               "id")
  trnadb_id <- lapply(json$results,"[[",
                      "trnadb_id")
  sprinzl_id <- lapply(json$results,"[[",
                       "sprinzl_id")
  database <- lapply(json$results,"[[",
                     "database")
  amino_acid <- lapply(json$results,"[[",
                       "amino_acid")
  anticodon <- lapply(json$results,"[[",
                      "anticodon")
  sequence <- lapply(json$results,"[[",
                     "sequence")
  structure <- lapply(json$results,"[[",
                      "structure")
  aligned_sequence <- lapply(json$results,"[[",
                             "aligned_sequence")
  aligned_structure <- lapply(json$results,"[[",
                              "aligned_structure")
  annotated_sequence <- lapply(json$results,"[[",
                                "annotated_sequence")
  annotated_structure <- lapply(json$results,"[[",
                                "annotated_structure")
  annotated_aligned_sequence <- lapply(json$results,"[[",
                                       "annotated_aligned_sequence")
  annotated_aligned_structure <- lapply(json$results,"[[",
                                        "annotated_aligned_structure")
  taxon_embl_code <- lapply(json$results,"[[",
                            "taxon_embl_code")
  taxon_id <- lapply(json$results,"[[",
                     "taxon_id")
  taxon_name <- lapply(json$results,"[[",
                       "taxon_name")
  taxon_synonyms <- lapply(json$results,"[[",
                           "taxon_synonyms")
  parent_clades <- lapply(json$results,"[[",
                          "database")
  reference <- lapply(json$results,"[[",
                      "reference")
  tRNAdb_version <- lapply(json$results,"[[",
                           "tRNAdb_version")
  version_details <- lapply(json$results,"[[",
                            "version_details")
  
  ans <- list(no = id,
              tRNAdb_id = trnadb_id,
              tRNAdb_sprinzl_id = sprinzl_id,
              tRNAdb_database = database,
              tRNA_length = rep_len(list(""), length(trnadb_id)),
              tRNA_type = amino_acid,
              tRNA_anticodon = anticodon,
              tRNA_seq = sequence,
              tRNA_str = structure,
              tRNA_CCA.end = rep_len(list(""), length(trnadb_id)),
              tRNAdb_algnd_seq = aligned_sequence,
              tRNAdb_algnd_str = aligned_structure,
              tRNAdb_annttd_seq = annotated_sequence,
              tRNAdb_annttd_str = annotated_structure,
              tRNAdb_aligned_annttd_seq = annotated_aligned_sequence,
              tRNAdb_aligned_annttd_str = annotated_aligned_structure,
              tRNAdb_taxon_embl_code =  taxon_embl_code,
              tRNAdb_taxon_id =  taxon_id,
              tRNAdb_taxon_name =  taxon_name,
              tRNAdb_taxon_synonyms =  taxon_synonyms,
              tRNAdb_parent_clades =  parent_clades,
              tRNAdb_reference =  reference,
              tRNAdb_version =  tRNAdb_version,
              tRNAdb_version_details =  version_details)
  ans <- purrr::map_depth(ans, 2, ~ifelse(is.null(.x), "", .x) )
  ans <- DataFrame(lapply(ans,unlist))
  ans <- .format_tRNAdb_sequences(ans)
  ans
}

# formating sequences ----------------------------------------------------------

.pos_letters <- function(x,chrs){
  lapply(chrs,
         function(chr){
           stringr::str_locate_all(x, chr)
         })
}

#' @importFrom rlang warn
.sanitize_structures <- function(df){
  str <- df$tRNA_str
  open <- .pos_letters(str,Structstrings::STRUCTURE_OPEN_CHR)
  close <- .pos_letters(str,Structstrings::STRUCTURE_CLOSE_CHR)
  lengthOpen <- lapply(open,function(z){lengths(z)})
  lengthClose <- lapply(close,function(z){lengths(z)})
  lengthMatch <- lapply(
    seq_along(lengthOpen),
    function(i){
      which(unlist(lengthOpen[[i]]) != unlist(lengthClose[[i]]))
    })
  f <- unique(unlist(lengthMatch))
  if(length(f) > 0L){
    rlang::warn(
      paste0(
      "Result from the tRNAdb contain invalid dot bracket annotation.\n",
      "The following tRNAdb ids contain the invalid structure ",
      "information: '",
      paste(df$tRNAdb_id[f],
            collapse = "', '"),
      "'"))
    strLengths <- unlist(lapply(str[f], width))
    newStr <- unlist(lapply(strLengths,
                            function(len){
                              paste(rep(".",len),collapse = "")
                            }))
    str[f] <- newStr
  }
  # this checks for validity
  str <- Structstrings::DotBracketStringSet(str)
  str
}

.sanitize_sequences <- function(df){
  seqs <- df$tRNA_seq
  f_dna <- which(df$tRNAdb_database == "tRNA_DNA" | 
                   df$tRNAdb_database == "mt-tRNA_DNA")
  f_rna <- which(df$tRNAdb_database == "tRNA_RNA" | 
                   df$tRNAdb_database == "mt-tRNA_RNA")
  seq_dna <- seqs[f_dna]
  seq_rna <- seqs[f_rna]
  if(length(seq_dna) > 0){
    seq_dna <- Biostrings::DNAStringSet(seq_dna)
  } else {
    seq_dna <- NULL
  }
  if(length(seq_rna) > 0){
    seq_rna <- Modstrings::sanitizeFromtRNAdb(seq_rna)
    seq_rna <- gsub("_","",seq_rna) # removes the insertion character
    seq_modrna <- Modstrings::ModRNAStringSet(seq_rna)
    seq_rna <- as(seq_modrna,"RNAStringSet")
    seq_dna_test <- as(seq_rna,"DNAStringSet")
    # if the ModRNAstringSet is actually a DNAStringset
    if(all(as.character(seq_dna_test) == as.character(seq_modrna))){
      seq_rna <- seq_dna_test
    } else {
      # if the ModRNAstringSet does contain modifications keep the ModRNAStringSet
      if(!all(as.character(seq_rna) == as.character(seq_modrna))){
        seq_rna <- seq_modrna
      }
    }
    rm(seq_dna_test)
    rm(seq_modrna)
  } else {
    seq_rna <- NULL
  }
  if(is(seq_rna,"ModRNAStringSet") || is(seq_rna,"RNAStringSet")){
    seq_dna <- as(seq_dna,"RNAStringSet")
  }
  if(is(seq_rna,"ModRNAStringSet")){
    seq_dna <- as(seq_dna,"ModRNAStringSet")
  }
  if(!is.null(seq_dna) &
     !is.null(seq_rna) &
     class(seq_rna) != class(seq_dna)){
    rlang::abort(
      paste0("Sequences sanitaization didn't succeed. Please report with ",
             "working example."))
  }
  seqs <- list(seq_dna,seq_rna) 
  seqs <- do.call(c,
                  seqs[!vapply(seqs,is.null,logical(1))])
  seqs <- seqs[c(f_dna,f_rna)]
  seqs
}


# extract trna db information --------------------------------------------------

.has_CCA_end <- function(strs){
  strList <- getBasePairing(strs)
  vapply(strList,
         function(str){
           end <- max(str$pos)
           # the last three nucleotides must be unpaired
           all(str[str$pos %in% (end-2):end,]$forward == 0)
         },
         logical(1))
}

#' @importFrom rlang warn abort
.format_tRNAdb_sequences <- function(df){
  # format some dot bracket misformats
  df$tRNA_str <- gsub("\\(",">",gsub("\\)","<",df$tRNA_str))
  # remove the underscore entries in sequence data
  seq <- df$tRNA_seq
  str <- df$tRNA_str
  if(any(stringr::str_detect(seq,"_") & 
         !(df$tRNAdb_database %in% c("tRNA_RNA","mt-tRNA_RNA")))){
    rlang::warn(paste0(
      "Unknown character \"_\" detected in the tRNA sequences. They will be ",
      "removed."))
    pos <- stringr::str_locate_all(seq,"_")
    f <- vapply(pos, function(p){nrow(p) > 0},logical(1))
    df$tRNA_seq[f] <- unlist(mapply(
      function(s,p){
        p2 <- c(0,as.numeric(as.character(p)),nchar(s)+1)
        p <- split(p2, rep(seq_len(nrow(p)+1),nrow(p)))
        paste(vapply(p,
                     function(z){
                       substr(s,z[1]+1,z[2]-1)
                     },
                     character(1)), collapse = "")
      },
      seq[f],
      pos[f],
      SIMPLIFY = FALSE))
    df$tRNA_str[f] <- unlist(mapply(
      function(s,p){
        p2 <- c(0,as.numeric(as.character(p)),nchar(s)+1)
        p <- split(p2, rep(seq_len(nrow(p)+1),nrow(p)))
        paste(vapply(p,
                     function(z){
                       substr(s,z[1]+1,z[2]-1)
                     },
                     character(1)), collapse = "")
      },
      str[f],
      pos[f],
      SIMPLIFY = FALSE))
  }
  # sanity check for matching sequence and structure length
  if(!all(vapply(seq,nchar,double(1)) == vapply(str,nchar,double(1)))){
    rlang::abort(
      paste0("Sequence and structure length do not match for some case:\n",
             "\nSequences:\n",
             paste(seq[vapply(seq,nchar,double(1)) != vapply(str,nchar,double(1))],
                   collapse = "\n"),
             "\nStructures:\n",
             paste(str[vapply(seq,nchar,double(1)) != vapply(str,nchar,double(1))],
                   collapse = "\n")))
  }
  rm(seq)
  rm(str)
  # since apparently not all dot bracket annotations are valid, we have to 
  # catch them. .sanitize_structures removes invalid structures. the
  # result is now valid.
  df$tRNA_seq <- .sanitize_sequences(df) 
  df$tRNA_str <- .sanitize_structures(df) 
  df$tRNA_length <- width(df$tRNA_seq)
  df$tRNA_CCA.end <- .has_CCA_end(df$tRNA_str)
  df$tRNAdb_algnd_seq = BStringSet(df$tRNAdb_algnd_seq)
  df$tRNAdb_algnd_str = BStringSet(df$tRNAdb_algnd_str)
  df$tRNAdb_annttd_seq = BStringSet(df$tRNAdb_annttd_seq)
  df$tRNAdb_annttd_str = BStringSet(df$tRNAdb_annttd_str)
  df$tRNAdb_aligned_annttd_seq = BStringSet(df$tRNAdb_aligned_annttd_seq)
  df$tRNAdb_aligned_annttd_str = BStringSet(df$tRNAdb_aligned_annttd_str)
  df
}

# convert result to GFF format compatible result

#' @rdname import.tRNAdb
#' @export
tRNAdb2GFF <- function(input) {
  .check_trnadb_granges(input, TRNADB_FEATURES)
  tRNAdb <- input
  # patch GRanges object with necessary columns for gff3 comptability
  S4Vectors::mcols(tRNAdb)$tRNA_seq <- 
    as.character(S4Vectors::mcols(tRNAdb)$tRNA_seq)
  S4Vectors::mcols(tRNAdb)$tRNA_str <- 
    as.character(S4Vectors::mcols(tRNAdb)$tRNA_str)
  S4Vectors::mcols(tRNAdb)$ID <- S4Vectors::mcols(tRNAdb)$tRNAdb_id
  S4Vectors::mcols(tRNAdb)$type <- "tRNA"
  S4Vectors::mcols(tRNAdb)$type <- 
    as.factor(S4Vectors::mcols(tRNAdb)$type)
  S4Vectors::mcols(tRNAdb)$source <- "tRNAdb"
  S4Vectors::mcols(tRNAdb)$source <- 
    as.factor(S4Vectors::mcols(tRNAdb)$source)
  S4Vectors::mcols(tRNAdb)$score <- NA
  S4Vectors::mcols(tRNAdb)$score <- 
    as.numeric(S4Vectors::mcols(tRNAdb)$score)
  S4Vectors::mcols(tRNAdb)$phase <- NA
  S4Vectors::mcols(tRNAdb)$phase <- 
    as.integer(S4Vectors::mcols(tRNAdb)$phase)
  S4Vectors::mcols(tRNAdb)$score <- 
    as.integer(S4Vectors::mcols(tRNAdb)$phase)
  # arrange columns in correct order
  S4Vectors::mcols(tRNAdb) <- 
    cbind(S4Vectors::mcols(tRNAdb)[,c("source",
                                      "type",
                                      "score",
                                      "phase",
                                      "ID")],
          S4Vectors::mcols(tRNAdb)[,-which(colnames(
            S4Vectors::mcols(tRNAdb)) %in% 
              c("source",
                "type",
                "score",
                "phase",
                "ID"))])
  return(tRNAdb)
}

#' .get_tRNAdb_tax_tree <- function(res){
#'   json <- httr2::resp_body_json(res)
#'   
#' }
#' 
#' 
#' #' @rdname import.tRNAdb
#' #' @export
#' import.tRNAdb.taxonomy <- function(dbURL = TRNA_DB_URL,
#'                                    verbose = FALSE){
#'   browser()
#'   # input check
#'   if(!.is_a_bool(verbose)){
#'     stop("'verbose' must be TRUE or FALSE")
#'   }
#'   # parse the db URL
#'   dbURL <- httr2::url_parse(dbURL)
#'   # get main result and establish session
#'   res <- .query_trna_db(dbURL, path = "get_tax_tree", args = list(), verbose = verbose)
#'   if(httr2::resp_is_error(res)){
#'     return(res)
#'   }
#'   .get_tRNAdb_tax_tree(res)
#' }
