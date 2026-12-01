# format_sumstats with save_format = "LDSC". LDSC forces
# allele_flip_check = TRUE, so this call loads dbSNP 155 from SNPlocs and
# takes minutes; it sits in its own file so its cost is visible.

test_that("format_sumstats with save_format LDSC flips to the reference, swaps A1/A2 and adds Z", {
    skip_without_ref37()
    # Three rows of the bundled eduAttainOkbay data, written as given.
    dt <- data.table::data.table(
        SNP = c("rs12987662", "rs9320913", "rs11712056"),
        CHR = c("2", "6", "3"),
        BP = c(100821548L, 98584733L, 49914397L),
        A1 = c("A", "A", "T"), A2 = c("C", "C", "C"),
        BETA = c(0.027, 0.024, 0.024), SE = c(0.003, 0.003, 0.003),
        P = c(2.693e-24, 2.457e-19, 3.304e-19), N = c(1000L, 1000L, 1000L))
    out <- unit_format(data.table::copy(dt), save_format = "LDSC")
    # Independent expectation: the reference base at each position decides
    # the flip; LDSC then wants the reference base in A2.
    genome <- BSgenome.Hsapiens.1000genomes.hs37d5::hs37d5
    ref <- unname(as.character(Biostrings::getSeq(
        genome, names = dt$CHR, start = dt$BP, end = dt$BP)))
    ord <- order(as.integer(dt$CHR), dt$BP)
    alt <- ifelse(dt$A1 == ref, dt$A2, dt$A1)
    beta <- ifelse(dt$A1 == ref, dt$BETA, -dt$BETA)
    expect_identical(out$SNP, dt$SNP[ord])
    expect_identical(out$A2, ref[ord])
    expect_identical(out$A1, alt[ord])
    expect_equal(out$BETA, beta[ord])
    expect_equal(out$Z, beta[ord] / dt$SE[ord])
    expect_identical(names(out)[1:5], c("SNP", "CHR", "BP", "A1", "A2"))
    expect_true(all(c("N", "Z") %in% names(out)))
    # LDSC needs N.
    expect_error(unit_format(dt[, !"N"], save_format = "LDSC"),
                 "LDSC requires an N column")
})
