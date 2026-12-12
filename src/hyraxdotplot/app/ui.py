from shiny import ui

ordering_sidebar = ui.sidebar(
    ui.h4("Contig ordering"),
    ui.navset_tab(
        ui.nav_panel("Query (X)", ui.output_ui("query_ordering")),
        ui.nav_panel("Target (Y)", ui.output_ui("target_ordering")),
    ),
    position="right",
    width=300,
    open="closed",
    id="ordering_sidebar",
)

app_ui = ui.TagList(
    ui.tags.head(
        ui.tags.link(rel="stylesheet", href="styles.css"),
        ui.tags.script(src="sortable.min.js"),
        ui.tags.script(src="contig_order.js"),
        ui.tags.script(src="favicon.js"),
    ),
    ui.page_sidebar(
        ui.sidebar(
            ui.h4("Input files"),
            ui.input_file(
                "query_fai", "Query assembly (X)", accept=[".fai"], multiple=False
            ),
            ui.input_file(
                "target_fai", "Target assembly (Y)", accept=[".fai"], multiple=False
            ),
            ui.input_select(
                "alignment_format",
                "Alignment format",
                choices={"paf": "PAF", "nucmer": "NUCMER coordinates"},
            ),
            ui.input_file(
                "alignment_file",
                "Alignment file",
                accept=[".paf", ".coords", ".txt", ".tsv"],
                multiple=False,
            ),
            ui.hr(),
            ui.h4("Coverage tracks"),
            ui.input_file(
                "query_coverage_file",
                "Query coverage (X)",
                accept=[".bed", ".bedgraph", ".bg", ".txt", ".tsv"],
                multiple=False,
            ),
            ui.input_file(
                "target_coverage_file",
                "Target coverage (Y)",
                accept=[".bed", ".bedgraph", ".bg", ".txt", ".tsv"],
                multiple=False,
            ),
            ui.help_text(
                "Optional coverage files containing at least four tab-separated columns: contig, start, end, and coverage"
            ),
            ui.input_checkbox("show_query_coverage", "Show query coverage", value=True),
            ui.input_checkbox(
                "show_target_coverage", "Show target coverage", value=True
            ),
            ui.hr(),
            ui.h4("Alignment filters"),
            ui.input_slider(
                "min_identity",
                "Minimum identity (%)",
                min=0,
                max=100,
                value=90,
                step=0.5,
            ),
            ui.input_numeric(
                "min_query_span", "Minimum query span (bp)", value=100, min=0, step=100
            ),
            ui.input_select(
                "strand",
                "Alignment orientation",
                choices={"both": "Both", "+": "Forward", "-": "Reverse"},
            ),
            ui.hr(),
            ui.h4("Plot appearance"),
            ui.input_text("plot_title", "Plot title", value="HyraxDotPlot"),
            ui.input_slider(
                "line_width",
                "Alignment line width",
                min=0.5,
                max=5,
                value=1.5,
                step=0.5,
            ),
            ui.input_checkbox("show_labels", "Show contig labels", value=True),
            ui.input_checkbox("show_boundaries", "Show contig boundaries", value=True),
            ui.input_slider(
                "identity_colour_range",
                "Identity colour range (%)",
                min=0,
                max=100,
                value=(90, 100),
                step=1,
            ),
            width=320,
        ),
        ui.card(
            ui.card_header("Dataset summary"),
            ui.output_text_verbatim("dataset_summary"),
        ),
        ui.layout_sidebar(
            ordering_sidebar,
            ui.card_header("Interactive genome dotplot"),
            ui.div(
                ui.output_ui("dotplot"),
                class_="dotplot-container",
                style="height: min(550px, 65vh);",
            ),
        ),
        fillable=False,
        title=ui.div(
            ui.tags.img(src="logo.png", alt="HyraxDotPlot logo", class_="app-logo"),
            ui.span("HyraxDotPlot v3", class_="app-title"),
            class_="app-brand",
        ),
        window_title="HyraxDotPlot v3",
    ),
)
