#' Build Mass-PMD Transformation Network
#'
#' Constructs a network of potential biochemical transformations based on
#' paired mass differences (PMD) between molecules in mass spectrometry data.
#' It writes both edge and node tables that can be imported directly into Gephi.
#'
#' @param mol_file Character. Path to a CSV file containing a `Mass` column.
#'   A `MolForm` column is used for node labels when available.
#' @param trans_file Character. Path to a CSV file containing `Name` and `Mass`
#'   columns.
#' @param error_term Numeric. Mass tolerance for matching transformations
#'   (default: 0.00001).
#' @param output_dir Character. Directory in which results are saved
#'   (default: `"mass_pmd_network"`).
#'
#' @return A data frame containing the network edges. Results are also written
#'   to files in `output_dir`.
#'
#' @details
#' The output files include:
#' \itemize{
#'   \item `edges.csv` - Gephi edge table with Source and Target columns.
#'   \item `nodes.csv` - Gephi node table with Id, Label, mz, MolForm, and degree columns.
#'   \item `network_stats.txt` - Network topology statistics.
#'   \item `node_attributes.csv` - Backward-compatible node attributes.
#'   \item `transformation_summary.csv` - Count of each transformation type.
#'   \item `sample_summary.csv` - Overall dataset summary.
#' }
#'
#' @examples
#' \dontrun{
#' edges <- build_mass_pmd_network(
#'     mol_file = "inflow.csv",
#'     trans_file = "Transformation_Database_07-2020.csv",
#'     error_term = 0.00001,
#'     output_dir = "MS_MolInfor1"
#' )
#' }
#'
#' @export
#' @importFrom dplyr filter mutate select count arrange desc bind_rows
#' @importFrom readr read_csv write_csv
#' @importFrom igraph graph_from_data_frame gorder gsize degree mean_distance diameter edge_density is_connected
#' @importFrom tools file_path_sans_ext
#' @importFrom utils write.table
build_mass_pmd_network <- function(
        mol_file,
        trans_file,
        error_term = 0.00001,
        output_dir = "mass_pmd_network"
) {
    library(dplyr)
    library(readr)
    library(igraph)

    old_options <- options(digits = 10)
    on.exit(options(old_options), add = TRUE)

    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    mol_data <- read_csv(mol_file, show_col_types = FALSE)
    trans_db <- read_csv(trans_file, show_col_types = FALSE)

    if (!"Mass" %in% colnames(mol_data)) {
        stop("mol_file must contain a 'Mass' column.")
    }
    if (!all(c("Name", "Mass") %in% colnames(trans_db))) {
        stop("trans_file must contain 'Name' and 'Mass' columns.")
    }
    if (nrow(trans_db) == 0) {
        stop("trans_file must contain at least one transformation.")
    }

    mol_data$Mass <- as.numeric(mol_data$Mass)
    trans_db$Mass <- as.numeric(trans_db$Mass)
    trans_db$Name <- as.character(trans_db$Name)

    if (anyNA(mol_data$Mass)) {
        stop("The 'Mass' column in mol_file must contain only numeric values.")
    }
    if (anyNA(trans_db$Mass)) {
        stop("The 'Mass' column in trans_file must contain only numeric values.")
    }

    if (!"MolForm" %in% colnames(mol_data)) {
        warning("mol_file has no 'MolForm' column; formulas in nodes.csv will be empty.")
        mol_data$MolForm <- NA_character_
    }
    mol_data$MolForm <- as.character(mol_data$MolForm)

    masses <- sort(unique(mol_data$Mass))
    mass_pairs <- expand.grid(
        Mass.x = masses,
        Mass.y = masses,
        stringsAsFactors = FALSE
    ) %>%
        filter(Mass.x > Mass.y) %>%
        mutate(PMD = Mass.x - Mass.y)

    if (!requireNamespace("progress", quietly = TRUE)) {
        message("The 'progress' package is not installed. Installing it now...")
        tryCatch(
            utils::install.packages(
                "progress",
                repos = "https://cloud.r-project.org"
            ),
            error = function(e) {
                warning("Failed to install 'progress': ", conditionMessage(e))
            }
        )
    }

    if (requireNamespace("progress", quietly = TRUE)) {
        pb <- progress::progress_bar$new(
            format = "Processing transformations [:bar] :percent (:current/:total) ETA: :eta",
            total = nrow(trans_db),
            clear = FALSE,
            width = 80
        )
        use_progress <- TRUE
    } else {
        warning("The 'progress' package could not be installed; using text progress instead.")
        use_progress <- FALSE
    }

    trans_matched <- lapply(seq_len(nrow(trans_db)), function(i) {
        trans <- trans_db[i, ]
        name <- trans$Name
        mass_diff <- trans$Mass

        if (use_progress) {
            pb$tick(tokens = list(current = i, total = nrow(trans_db)))
        } else if (
            i %% max(1, floor(nrow(trans_db) / 10)) == 0 ||
                i == nrow(trans_db)
        ) {
            cat(sprintf(
                "Progress: %d%% (%d/%d)\n",
                round(i / nrow(trans_db) * 100),
                i,
                nrow(trans_db)
            ))
        }

        mass_pairs %>%
            filter(abs(PMD - mass_diff) <= error_term) %>%
            mutate(Trans_Name = name, Trans_Mass = mass_diff)
    }) %>%
        bind_rows()

    if (nrow(trans_matched) == 0) {
        warning("No matching transformation found.")
        return(NULL)
    }

    edges <- trans_matched %>%
        select(Source = Mass.x, Target = Mass.y, PMD, Trans_Name)
    write_csv(edges, file.path(output_dir, "edges.csv"))

    g <- graph_from_data_frame(edges, directed = TRUE)

    num_nodes <- gorder(g)
    num_edges <- gsize(g)
    avg_degree <- mean(degree(g))
    connected <- is_connected(g, mode = "weak")
    avg_path_length <- if (connected) {
        mean_distance(g, directed = TRUE)
    } else {
        NA
    }
    network_diameter <- if (connected) {
        diameter(g, directed = TRUE)
    } else {
        NA
    }
    density <- edge_density(g)

    network_stats <- data.frame(
        Metric = c(
            "Number of Nodes",
            "Number of Edges",
            "Average Degree",
            "Average Path Length",
            "Diameter",
            "Density"
        ),
        Value = c(
            num_nodes,
            num_edges,
            avg_degree,
            avg_path_length,
            network_diameter,
            density
        )
    )
    write.table(
        network_stats,
        file.path(output_dir, "network_stats.txt"),
        row.names = FALSE,
        quote = FALSE,
        sep = "\t"
    )

    node_degree <- degree(g, mode = "all")
    node_in_degree <- degree(g, mode = "in")
    node_out_degree <- degree(g, mode = "out")
    node_ids <- names(node_degree)
    node_mass <- as.numeric(node_ids)
    node_formula <- vapply(node_mass, function(mz) {
        formulas <- unique(mol_data$MolForm[mol_data$Mass == mz])
        formulas <- formulas[!is.na(formulas) & nzchar(trimws(formulas))]
        if (length(formulas) == 0) {
            return(NA_character_)
        }
        paste(formulas, collapse = "; ")
    }, character(1))

    nodes <- data.frame(
        Id = node_ids,
        Label = ifelse(is.na(node_formula), node_ids, node_formula),
        mz = node_mass,
        MolForm = node_formula,
        Degree = unname(node_degree),
        In_Degree = unname(node_in_degree),
        Out_Degree = unname(node_out_degree),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    write_csv(nodes, file.path(output_dir, "nodes.csv"))

    node_attr <- data.frame(
        Mass = node_mass,
        MolForm = node_formula,
        Num_Transformations = unname(node_degree)
    )
    write_csv(node_attr, file.path(output_dir, "node_attributes.csv"))

    trans_summary <- edges %>%
        count(Trans_Name, name = "Count") %>%
        arrange(desc(Count))
    write_csv(
        trans_summary,
        file.path(output_dir, "transformation_summary.csv")
    )

    sample_summary <- data.frame(
        Sample = tools::file_path_sans_ext(basename(mol_file)),
        Total_Transformations = nrow(edges),
        Total_Nodes = nrow(nodes),
        Nodes_With_Formula = sum(!is.na(nodes$MolForm))
    )
    write_csv(sample_summary, file.path(output_dir, "sample_summary.csv"))

    message("Transformation network analysis completed and saved to: ", output_dir)
    return(edges)
}
