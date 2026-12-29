library(tRNAdbImport)

context("tRNAdbImport")
test_that("tRNAdbImport:",{
  httptest::skip_if_disconnected(url = "https://tdb.bioinf.uni-leipzig.de/")
  expect_warning(gr <- import.tRNAdb(organism = "Saccharomyces cerevisiae",
                                     amino_acid = c("Phe","Ala")),
                 "Unknown character ")
  expect_equal(c("no","tRNAdb_id","tRNAdb_sprinzl_id","tRNAdb_database","tRNA_length",
                 "tRNA_type","tRNA_anticodon","tRNA_seq","tRNA_str","tRNA_CCA.end",
                 "tRNAdb_algnd_seq","tRNAdb_algnd_str","tRNAdb_annttd_seq","tRNAdb_annttd_str","tRNAdb_aligned_annttd_seq",
                 "tRNAdb_aligned_annttd_str","tRNAdb_taxon_embl_code","tRNAdb_taxon_id","tRNAdb_taxon_name","tRNAdb_taxon_synonyms",
                 "tRNAdb_parent_clades","tRNAdb_reference","tRNAdb_version","tRNAdb_version_details"),
               colnames(mcols(gr)))
  #
  expect_true(istRNAdbGRanges(gr))
  #
  length <- as.numeric(S4Vectors::mcols(gr)$tRNA_length)
  expect_equal(length,BiocGenerics::width(S4Vectors::mcols(gr)$tRNA_seq))
  expect_equal(length,BiocGenerics::width(S4Vectors::mcols(gr)$tRNA_str))
  #
  expect_type(mcols(gr)$no, "integer")
  expect_type(mcols(gr)$tRNA_length, "integer")
  expect_type(mcols(gr)$tRNA_type, "character")
  expect_type(mcols(gr)$tRNA_anticodon, "character")
  expect_type(mcols(gr)$tRNA_seq, "S4")
  expect_type(mcols(gr)$tRNA_str, "S4")
  expect_type(mcols(gr)$tRNA_CCA.end, "logical")
  expect_type(mcols(gr)$tRNAdb_id, "character")
  expect_type(mcols(gr)$tRNAdb_taxon_name, "character")
  expect_type(mcols(gr)$tRNAdb_taxon_id, "integer")
  #
  gff <- tRNAdb2GFF(gr)
  expect_type(mcols(gff)$source, "integer")
  expect_true(is.factor(mcols(gff)$source))
  expect_type(mcols(gff)$type, "integer")
  expect_true(is.factor(mcols(gff)$type))
  expect_type(mcols(gff)$score, "integer")
  expect_type(mcols(gff)$phase, "integer")
  expect_type(mcols(gff)$ID, "character")
  # 
  expect_type(mcols(gff)$no, "integer")
  expect_type(mcols(gff)$tRNA_length, "integer")
  expect_type(mcols(gff)$tRNA_type, "character")
  expect_type(mcols(gff)$tRNA_anticodon, "character")
  expect_type(mcols(gff)$tRNA_seq, "character")
  expect_type(mcols(gff)$tRNA_str, "character")
  expect_type(mcols(gff)$tRNA_CCA.end, "logical")
  expect_type(mcols(gff)$tRNAdb_id, "character")
  expect_type(mcols(gff)$tRNAdb_taxon_name, "character")
  expect_type(mcols(gff)$tRNAdb_taxon_id, "integer")
  #
  mcols(gr)$tRNA_seq <- NULL
  expect_warning(expect_false(istRNAdbGRanges(gr)),
                 "Input GRanges object does not meet the requirements of the")
  expect_warning(expect_false(tRNAdbImport:::.check_trnadb_granges(data.frame())),
                 "Input is not a GRanges object")
  # other general input tests
  gr <- import.tRNAdb(trnadb_id = "tdbD00000785")
  expect_true(istRNAdbGRanges(gr))
  gr <- import.tRNAdb(sequence = list("3"="AGCT", "10" = "AAAT"),
                      organism = "Bos taurus")
  expect_true(istRNAdbGRanges(gr))
  expect_warning(gr <- import.tRNAdb(organism = "Saccharomyces cerevisiae",
                                   anticodon = c("GAA","CAT")),
               "Unknown character")
  expect_true(istRNAdbGRanges(gr))
  # verbose output
  expect_output(import.tRNAdb(trnadb_id = "tdbD00000785", verbose = TRUE))
  expect_output(import.tRNAdb(sequence = list("3"="AGCT", "10" = "AAAT"),
                              organism = "Bos taurus",
                              verbose = TRUE))
})

context("input failure and warning tests")
test_that("input failure and warning test:",{
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search()
  expect_type(actual,"list")
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(list(test = "12"))
  expect_type(actual,"list")
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(database = "test")
  expect_named(actual,c("database"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(organism = "test")
  expect_named(actual,c("organism"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(organism_synonym_search = FALSE)
  expect_named(actual,c("organism_synonym_search"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(clade = "test")
  expect_named(actual,c("clade"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(ncbi_id = "test")
  expect_named(actual,c("ncbi_id"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(amino_acid = "test")
  expect_named(actual,c("amino_acid"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(anticodon = "comment")
  expect_named(actual,c("anticodon"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(sequence = "comment")
  expect_named(actual,c("sequence"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(structure = "comment")
  expect_named(actual,c("structure"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(reference = "comment")
  expect_named(actual,c("reference"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(trnadb_id = "comment")
  expect_named(actual,c("trnadb_id"))
  actual <- tRNAdbImport:::.assemble_args_for_tRNA_db_search(sprinzl_id = "comment")
  expect_named(actual,c("sprinzl_id"))
})

context("input failure and warning tests")
test_that("input failure and warning test:",{
  expect_error(
    tRNAdbImport:::.has_CCA_end(),
    'argument "strs" is missing'
  )
  expect_error(
    tRNAdbImport:::.has_CCA_end("")
  )
  expect_error(tRNAdbImport:::.checkValueValidity("a", c("b","c")),
               "'a' must be one of the following values: 'b', 'c'")
  httptest::skip_if_disconnected(url = "https://tdb.bioinf.uni-leipzig.de/")
  expect_error(import.tRNAdb.id(tdbID = "tdbD0000078500"))
})
