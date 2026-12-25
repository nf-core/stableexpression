from dash_extensions.enrich import dcc
import dash_mantine_components as dmc
from src.utils import style
from src.components.right_sidebars import gene_sidebar, sample_sidebar


def get_center_card(section_id: str, sidebar):
    return dmc.Card(
        dmc.Grid(
            children=[
                dmc.GridCol(
                    dcc.Graph(id=f"{section_id}-graph", figure={}, style=style.GRAPH),
                    span=9,
                ),
                dmc.GridCol(
                    sidebar,
                    span=3,
                ),
            ],
            grow=True
        ),
        id=f"{section_id}-card",
        shadow="sm",
        radius="md",
        style=style.CARD,
        withBorder=True,
    )


gene_card = get_center_card("gene", gene_sidebar)

sample_card = get_center_card("sample", sample_sidebar)
