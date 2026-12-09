from shiny import ui

app_ui = ui.page_sidebar(
    ui.sidebar(
        ui.h4("Input files"),
        ui.input_file("query_fai", "Query assembly (X)", accept=[".fai"], multiple=False),
        ui.input_file("target_fai", "Target assembly (X)", accept=[".fai"], multiple=False),       
        ui.input_select("alignment_format", "Alignment format", choices={"paf": "PAF", "nucmer": "NUCMER coordinates"}),
        ui.input_file("alignment_file", "Alignment file", accept=[".paf", ".coords", ".txt", ".tsv"], multiple=False),       
        ui.hr(),
        ui.h4("Alignment filters"),
        ui.input_slider("min_identity", "Minimum identity (%)", min = 0, max = 100, value = 90, step = 0.5),
        ui.input_numeric("min_query_span", "Minimum query span (bp)", value = 1000, min = 0, step = 100),
        ui.input_select("strand", "Alignment orientation", choices = {"both": "Both", "+": "Forward", "-": "Reverse"}),
        ui.hr(),
        ui.h4("Plot appearance"),
        ui.input_text("plot_title", "Plot title", value="HyraxDotPlot"),
        ui.input_slider("line_width", "Alignment line width", min=0.5, max = 5, value = 1.5, step = 0.5),
        ui.input_checkbox("show_labels", "Show contig labels", value=True),
        ui.input_checkbox("show_boundaries", "Show contig boundaries", value=True),
        ui.input_slider("Identity_colour_range", "Identity colour range (%)", min=0, max = 100, value = (90,100), step = 1),
        width = 320,
    ),

    ui.card(ui.card_header("Dataset summary"), ui.output_text_verbatim("dataset_summary")), 

    ui.card(ui.card_header("Interactive genome dotplot"), ui.output_ui("dotplot")),   

    title = "HyraxDotPlot v3",
    fillable = False,                
)