test_that("build_mass_pmd_network writes matching Gephi node and edge tables", {
    test_dir <- file.path(tempdir(), "mass-pmd-network-test")
    dir.create(test_dir, recursive = TRUE, showWarnings = FALSE)

    mol_file <- file.path(test_dir, "molecules.csv")
    trans_file <- file.path(test_dir, "transformations.csv")
    output_dir <- file.path(test_dir, "output")

    write.csv(
        data.frame(
            Mass = c(100, 110, 125),
            MolForm = c("C4H4O3", "C5H6O3", "C6H6O3")
        ),
        mol_file,
        row.names = FALSE
    )
    write.csv(
        data.frame(
            Name = c("plus10", "plus15", "plus25"),
            Mass = c(10, 15, 25)
        ),
        trans_file,
        row.names = FALSE
    )

    edges <- build_mass_pmd_network(
        mol_file = mol_file,
        trans_file = trans_file,
        error_term = 1e-8,
        output_dir = output_dir
    )
    nodes <- read.csv(file.path(output_dir, "nodes.csv"), check.names = FALSE)

    expect_s3_class(edges, "data.frame")
    expect_equal(nrow(edges), 3)
    expect_named(
        nodes,
        c("Id", "Label", "mz", "MolForm", "Degree", "In_Degree", "Out_Degree")
    )
    expect_setequal(nodes$Id, unique(c(edges$Source, edges$Target)))
    nodes <- nodes[order(nodes$mz), ]
    expect_equal(nodes$MolForm, c("C4H4O3", "C5H6O3", "C6H6O3"))
})
