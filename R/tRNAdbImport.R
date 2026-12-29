#' @title 
#' tRNAdbImport: Importing from to tRNAdb and mitotRNAdb as GRanges
#' 
#' @author Felix G M Ernst [aut]
#' 
#' @description
#' The tRNAdb (Jühling et al. 2009) is a compilation of tRNA 
#' sequences and tRNA genes. It is a follow up version of the database of 
#' Sprinzl et al. 2005.
#' 
#' Using `tRNAdbImport` the tRNAdb can be accessed as outlined on the website 
#' [http://trna.bioinf.uni-leipzig.de/](http://trna.bioinf.uni-leipzig.de/) and 
#' the results are returned as a `GRanges` object.
#'
#' @section Manual:
#' Please refer to the tRNAdbImport vignette for an example how to work and 
#' use the package: \href{../doc/tRNAdbImport.html}{tRNAdbImport} 
#' 
#' @seealso [import.tRNAdb()] for examples
#' 
#' @references 
#' Jühling F, Mörl M, Hartmann RK, Sprinzl M, Stadler PF, Pütz J. 2009. "tRNAdb 
#' 2009: compilation of tRNA sequences and tRNA genes." Nucleic Acids Research, 
#' Volume 37 (suppl_1): D159–162. doi:10.1093/nar/gkn772.
#' 
#' _PACKAGE
#' @name tRNAdbImport
NULL

#' @import methods
#' @import GenomicRanges
#' @import Biostrings
#' @import Structstrings
#' @import Modstrings
#' @import tRNA
NULL

#' @rdname tRNAdbImport
#' @export
TRNA_DB_URL <- "https://tdb.bioinf.uni-leipzig.de/"

# constants --------------------------------------------------------------------

TRNA_DB_VERIFIED <- c("verified sequence" = TRUE,
                      "unverified sequence" = FALSE,
                      "not verifiable sequence" = NA)
TRNA_DB_TYPE <- c("trna","mttrna","trna_rna","mttrna_rna")

TRNADB_FEATURES <- unique(c(
  tRNA:::TRNA_FEATURES,
  "tRNAdb_id",
  "tRNAdb_sprinzl_id",
  "tRNAdb_database",
  "tRNA_length",
  "tRNA_type",
  "tRNA_anticodon",
  "tRNA_seq",
  "tRNA_str",
  "tRNA_CCA.end",
  "tRNAdb_algnd_seq",
  "tRNAdb_algnd_str",
  "tRNAdb_annttd_seq",
  "tRNAdb_annttd_str",
  "tRNAdb_aligned_annttd_seq",
  "tRNAdb_aligned_annttd_str",
  "tRNAdb_taxon_embl_code",
  "tRNAdb_taxon_id",
  "tRNAdb_taxon_name",
  "tRNAdb_taxon_synonyms",
  "tRNAdb_parent_clades",
  "tRNAdb_reference",
  "tRNAdb_version",
  "tRNAdb_version_details"
))

TRNA_DB_API_METHODS <- c("api" = "POST",
                         "get_entry" = "POST",
                         "export" = "POST",
                         "export/status" = "GET",
                         "export/download" = "GET",
                         "get_tax_tree" = "GET")
