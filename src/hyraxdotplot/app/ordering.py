from shiny import ui

from hyraxdotplot.assembly import Assembly


def create_contig_ordering(assembly: Assembly, input_id: str, dataset_id: str):
    """Create a sortable list, representing an assembly"""
    items = [
        ui.tags.li(
            ui.span("::", class_="contig-drag-handle", aria_hidden="true"),
            ui.div(
                ui.div(contig.name, class_="contig-name"),
                ui.div(f"{contig.length:,} bp", class_="contig-length"),
                class_="contig-details",
            ),
            class_="contig-item",
            data_contig=contig.name,
            data_length=str(contig.length),
        )
        for contig in assembly.contigs.values()
    ]

    return ui.div(
        ui.p(
            f"{assembly.contig_count:,} contigs",
            class_="text-muted small",
        ),
        ui.div(
            ui.tags.button(
                "Reset",
                type="button",
                class_="btn btn-sm btn-outline-secondary",
                data_order_action="reset",
            ),
            ui.tags.button(
                "By length",
                type="button",
                class_="btn btn-sm btn-outline-secondary",
                data_order_action="length",
            ),
            ui.tags.button(
                "Reverse",
                type="button",
                class_="btn btn-sm btn-outline-secondary",
                data_order_action="reverse",
            ),
            class_="contig-order-controls",
        ),
        ui.tags.ul(
            *items,
            class_="contig-sortable-list",
            data_input_id=input_id,
            data_dataset_id=dataset_id,
        ),
        ui.p(
            "Drag the handles to rearrange contigs.",
            class_="text-muted small",
        ),
        class_="contig-order-panel",
    )
