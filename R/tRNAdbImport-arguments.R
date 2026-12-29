
# assemble arguments for api calls
.assemble_args_for_tRNA_db_search <- function(database,
                                              organism, 
                                              organism_synonym_search, 
                                              clade, 
                                              ncbi_id, 
                                              amino_acid, 
                                              anticodon,
                                              sequence,
                                              structure,
                                              reference,
                                              trnadb_id,
                                              sprinzl_id){
  # base values
  args <- list()
  #
  if(!missing(database) && length(database) >= 1L && !all(is.na(database)) && 
     all(database != "")){
    args[["database"]] <- database
  }
  #
  if(!missing(organism) && length(organism) == 1L && !is.na(organism) 
     && organism != ""){
    args[["organism"]] <- organism
  }
  #
  if(!missing(organism_synonym_search) && !is.na(organism_synonym_search) 
     && .is_a_bool(organism_synonym_search)){
    args[["organism_synonym_search"]] <- organism_synonym_search
  }
  #
  if(!missing(clade) && length(clade) == 1L && !is.na(clade) && clade != ""){
    args[["clade"]] <- clade
  }
  #
  if(!missing(ncbi_id) && length(ncbi_id) == 1L && !is.na(ncbi_id) && 
     ncbi_id != ""){
    args[["ncbi_id"]] <- ncbi_id
  }
  #
  if(!missing(amino_acid) && all(!is.na(amino_acid)) && all(amino_acid != "")){
    args[["amino_acid"]] <- amino_acid
  }
  #
  if(!missing(anticodon) && all(!is.na(anticodon)) && all(anticodon != "")){
    args[["anticodon"]] <- anticodon
  }
  #
  if(!missing(sequence) && all(!is.na(sequence)) && all(sequence != "")
     && all(names(sequence) != "") ){
    args[["sequence"]] <- sequence
  }
  #
  if(!missing(structure) && all(!is.na(structure)) && all(structure != "")
     && all(names(structure) != "") ){
    args[["structure"]] <- structure
  }
  #
  if(!missing(reference) && length(reference) == 1L && !is.na(reference) && 
     reference != ""){
    args[["reference"]] <- reference
  }
  #
  if(!missing(trnadb_id) && all(!is.na(trnadb_id)) && all(trnadb_id != "")){
    args[["trnadb_id"]] <- trnadb_id
  }
  #
  if(!missing(sprinzl_id) && all(!is.na(sprinzl_id)) && all(sprinzl_id != "")){
    args[["sprinzl_id"]] <- sprinzl_id
  }
  #
  args
}
