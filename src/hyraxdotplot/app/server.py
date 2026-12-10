from uuid import uuid4

from shiny import reactive, render, req

from hyraxdotplot.app.data import load_data
from hyraxdotplot.app.embed import embed_bokeh_plot
from hyraxdotplot.app.ordering import create_contig_ordering
from hyraxdotplot.filtering import AlignmentFilter, filter_alignments
from hyraxdotplot.plotting.config import DotPlotConfig
from hyraxdotplot.plotting.dotplot import create_dotplot
from hyraxdotplot.projection import project_alignments


def server(input, output, session):
    """Define the reactive behaviour of HyraxDotPlot v3"""

    @reactive.calc
    def loaded_data():
        query_file = input.query_fai()
        target_file = input.target_fai()
        alignment_file = input.alignment_file()

        req(query_file, target_file, alignment_file)
        return load_data(
            query_path=query_file[0]["datapath"],
            target_path=target_file[0]["datapath"],
            alignment_path=alignment_file[0]["datapath"],
            alignment_format=input.alignment_format(),
        )

    @reactive.calc
    def dataset_id():
        loaded_data()
        return uuid4().hex

    @render.ui
    def query_ordering():
        data = loaded_data()
        return create_contig_ordering(
            assembly=data.query_assembly,
            input_id="query_contig_order",
            dataset_id=dataset_id(),
        )

    @render.ui
    def target_ordering():
        data = loaded_data()
        return create_contig_ordering(
            assembly=data.target_assembly,
            input_id="target_contig_order",
            dataset_id=dataset_id(),
        )

    @reactive.calc
    def query_assembly():
        original = loaded_data().query_assembly

        if not input["query_contig_order"].is_set():
            return original

        order_data = input["query_contig_order"]()

        if not order_data:
            return original

        if order_data["dataset_id"] != dataset_id():
            return original

        return original.reorder(order_data["order"])

    @reactive.calc
    def target_assembly():
        original = loaded_data().target_assembly

        if not input["target_contig_order"].is_set():
            return original

        order_data = input["target_contig_order"]()

        if not order_data:
            return original

        if order_data["dataset_id"] != dataset_id():
            return original

        return original.reorder(order_data["order"])

    @reactive.calc
    def filtered_alignments():
        data = loaded_data()
        strand = input.strand()

        config = AlignmentFilter(
            min_identity=input.min_identity(),
            min_query_span=int(input.min_query_span()),
            strand=None if strand == "both" else strand,
        )
        return filter_alignments(data.alignments, config)

    @reactive.calc
    def projected_alignments():
        data = loaded_data()
        return project_alignments(
            filtered_alignments(),
            query_assembly(),
            target_assembly(),
        )

    @reactive.calc
    def plot_config():
        identity_min, identity_max = input.identity_colour_range()
        req(identity_min < identity_max)
        return DotPlotConfig(
            title=input.plot_title(),
            width=900,
            height=650,
            line_width=input.line_width(),
            show_contig_boundaries=input.show_boundaries(),
            show_contig_labels=input.show_labels(),
            identity_min=identity_min,
            identity_max=identity_max,
        )

    @render.ui
    def dotplot():
        plot = create_dotplot(
            projected_alignments(),
            query_assembly(),
            target_assembly(),
            plot_config(),
        )
        plot.sizing_mode = "stretch_both"
        return embed_bokeh_plot(plot)

    @render.text
    def dataset_summary():
        if not all([input.query_fai(), input.target_fai(), input.alignment_file()]):
            return "Please upload all three input files required."
        try:
            data = loaded_data()
            filtered = filtered_alignments()
        except (ValueError, OSError) as exc:
            return f"Input error: {exc}"

        total = data.alignment_count
        retained = len(filtered)

        percentage = 100 * retained / total if total > 0 else 0

        return (
            f"Query contigs: "
            f"{data.query_assembly.contig_count:,}\n"
            f"Query assembly: "
            f"{data.query_assembly.total_length:,}\n"
            f"Target contigs: "
            f"{data.target_assembly.contig_count:,}\n"
            f"Target assembly: "
            f"{data.target_assembly.total_length:,}\n"
            f"Total alignments: {total:,}\n"
            f"Displayed alignments: {retained:,}\n"
            f"Retained: {percentage:.2f}%"
        )
