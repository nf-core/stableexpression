import dash_mantine_components as dmc
from dash_iconify import DashIconify
from src.components import core, tables
from src.utils import style

gene_icon = DashIconify(icon="material-symbols:genetics", width=20)
sample_icon = DashIconify(icon="healthicons:medical-sample", width=20)
gene_table_icon = DashIconify(icon="ic:baseline-dashboard-customize", width=20)


tabs = dmc.Tabs(
    children=[
        dmc.TabsList(
            children=[
                dmc.TabsTab(
                    dmc.Text("Counts / gene", fw=500),
                    className="genes-tabitem",
                    color="teal",
                    leftSection=gene_icon,
                    value="genes",
                    style=style.HEADER_TABLIST_ITEM,
                ),
                dmc.TabsTab(
                    dmc.Text("Counts / sample", fw=500),
                    className="samples-tabitem",
                    leftSection=sample_icon,
                    value="samples",
                    color="blue",
                    style=style.HEADER_TABLIST_ITEM,
                ),
                dmc.TabsTab(
                    dmc.Text("Statistics - all genes", fw=500),
                    leftSection=gene_table_icon,
                    value="gene_stats",
                    color="orange",
                    style=style.HEADER_TABLIST_ITEM,
                ),
            ],
            style=style.HEADER_TABLIST,
        ),
        dmc.TabsPanel(
            children=[
                core.gene_card,
            ],
            style=style.TABS_PANEL,
            value="genes",
        ),
        dmc.TabsPanel(
            children=[
                core.sample_card,
            ],
            style=style.TABS_PANEL,
            value="samples",
        ),
        dmc.TabsPanel(
            children=[tables.all_genes_stats_table],
            style=style.TABS_PANEL,
            value="gene_stats",
        ),
    ],
    id="tabs",
    variant="default",
    radius="md",
    orientation="horizontal",
    placement="right",
    value="genes",
    persistence=True,
    persisted_props=["value"],
    persistence_type="session",
    style=style.TAB,
)

light_dark_toggle = dmc.Tooltip(
    label="Switch light / dark mode",
    position="bottom",
    offset=-20,
    color="black",
    children=[
        dmc.ColorSchemeToggle(
            lightIcon=DashIconify(icon="radix-icons:sun", width=30),
            darkIcon=DashIconify(icon="radix-icons:moon", width=30),
            color="yellow",
            size="xl",
            m="xl",
            id="color-scheme-toggle",
        ),
    ]
)

header = dmc.Grid(
    children=[
        dmc.GridCol(tabs, span=43),
        dmc.GridCol(light_dark_toggle, span=1, style={"marginTop": "-8px"}),
    ],
    columns=48,
    grow=True,
)
