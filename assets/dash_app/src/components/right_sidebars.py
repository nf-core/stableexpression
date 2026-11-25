import dash_mantine_components as dmc
from src.utils import style
from src.utils.data_management import DataManager

NB_SAMPLES_DEFAULT = 10

data_manager = DataManager()

sorted_genes = data_manager.get_sorted_genes()
nb_sections = data_manager.get_nb_sections()
sorted_samples = data_manager.get_sorted_samples()

# ------------------------------------------------------
# GENES
# ------------------------------------------------------

gene_selection_stack = dmc.Stack(
    [
        dmc.MultiSelect(
            id="gene-dropdown",
            label=dmc.Text("Genes to display", fw=600, style={"paddingBottom": "5px"}),
            placeholder="Select genes of interest",
            nothingFoundMessage="No gene found",
            data=sorted_genes,
            value=sorted_genes[:nb_sections],
            w=400,
            clearable=True,
            searchable=True,
            limit=100,
            maxValues=20,
            size="sm",
            checkIconPosition="right",
            hidePickedOptions=True,
            disabled=False,
            persistence=True,
            persisted_props=["value"],
            persistence_type="session",
            # style=style.DROPDOWN,
            comboboxProps={
                "shadow": "md",
                "transitionProps": {"transition": "pop", "duration": 200},
            },
        ),
    ],
    align="stretch",
    gap="xl",
)

gene_graph_stats_display_stack = dmc.Stack(
    [
        dmc.Text(
            "Display mean / standard deviation",
            style=style.STACK_SUBSECTION_TITLE,
        ),
        dmc.SegmentedControl(
            id="gene-graph-boxmean",
            value="sd",
            color="teal",
            data=[
                {"value": False, "label": "None"},
                {"value": True, "label": "Mean only"},
                {"value": "sd", "label": "Mean + Std"},
            ],
            mb=10,
        ),
    ],
    align="center",
    gap="xl",
)

gene_graph_points_display_stack = dmc.Stack(
    [
        dmc.Text("Display points", style=style.STACK_SUBSECTION_TITLE),
        dmc.SegmentedControl(
            id="gene-graph-display-points",
            value="outliers",
            color="teal",
            data=[
                {"value": "outliers", "label": "Outliers"},
                {"value": "suspectedoutliers", "label": "Suspected Outliers"},
                {"value": "all", "label": "All points"},
            ],
            mb=10,
        ),
        dmc.Text(
            "Position of points relatively to boxes",
            style=style.STACK_SUBSECTION_TITLE,
        ),
        dmc.Slider(
            id="gene-graph-pointpos",
            value=-1.8,
            color="teal",
            min=-2,
            max=2,
            step=0.01,
            size="lg",
            updatemode="drag",
            persistence=True,
            persisted_props=["value"],
            persistence_type="session",
        ),
        dmc.Text(
            "Spreading of displayed points (jitter)",
            style=style.STACK_SUBSECTION_TITLE,
        ),
        dmc.Slider(
            id="gene-graph-jitter",
            value=0.3,
            color="teal",
            min=0,
            max=1,
            step=0.01,
            size="lg",
            updatemode="drag",
            persistence=True,
            persisted_props=["value"],
            persistence_type="session",
        ),
    ],
    align="center",
    gap="xl",
)

gene_sidebar = dmc.Accordion(
    value="gene_selection",
    children=[
        dmc.AccordionItem(
            [
                dmc.AccordionControl("Gene selection"),
                dmc.AccordionPanel(gene_selection_stack),
            ],
            value="gene_selection",
        ),
        dmc.AccordionItem(
            [
                dmc.AccordionControl("Statistics display"),
                dmc.AccordionPanel(gene_graph_stats_display_stack),
            ],
            value="gene_stats_display",
        ),
        dmc.AccordionItem(
            [
                dmc.AccordionControl("Points display"),
                dmc.AccordionPanel(gene_graph_points_display_stack),
            ],
            value="gene_points_display",
        ),
    ],
    id="sidebar-genes-items",
    style={"marginTop": "20px"},
)

# ------------------------------------------------------
# SAMPLES
# ------------------------------------------------------

sample_selection_stack = dmc.Stack(
    [
        dmc.MultiSelect(
            id="sample-dropdown",
            label="Select list of samples to visualise",
            placeholder="Select samples",
            nothingFoundMessage="No samples found",
            data=sorted_samples,
            value=sorted_samples[:NB_SAMPLES_DEFAULT],
            w=400,
            clearable=True,
            searchable=True,
            limit=100,
            maxValues=20,
            size="sm",
            checkIconPosition="right",
            hidePickedOptions=True,
            disabled=False,
            persistence=True,
            persisted_props=["value"],
            persistence_type="session",
            # style=style.DROPDOWN,
            comboboxProps={
                "shadow": "md",
                "transitionProps": {"transition": "pop", "duration": 200},
            },
        ),
    ],
    align="left",
    gap="xl",
)


sample_graph_plot_type_stack = dmc.Stack(
    [
        dmc.Text("Type of plot", style=style.STACK_SUBSECTION_TITLE),
        dmc.SegmentedControl(
            id="curve-type",
            value="kde",
            color="teal",
            data=[
                {"value": "histogram", "label": "Histogram"},
                {"value": "kde", "label": "Kde"},
                {"value": "boxplot", "label": "Box-plot"},
            ],
            mb=10,
        ),
    ],
    align="left",
    gap="xl",
)


boxplot_customisation_stack = dmc.Stack(
    [
        dmc.Text(
            "Display mean / standard deviation",
            style=style.STACK_SUBSECTION_TITLE,
        ),
        dmc.SegmentedControl(
            id="sample-graph-boxmean",
            value="sd",
            color="teal",
            data=[
                {"value": False, "label": "None"},
                {"value": True, "label": "Mean only"},
                {"value": "sd", "label": "Mean + Std"},
            ],
            mb=10,
        ),
        dmc.Text("Display points", style=style.STACK_SUBSECTION_TITLE),
        dmc.SegmentedControl(
            id="sample-graph-display-points",
            value="outliers",
            color="teal",
            data=[
                {"value": "outliers", "label": "Outliers"},
                {"value": "suspectedoutliers", "label": "Suspected Outliers"},
                {"value": "all", "label": "All points"},
            ],
            mb=10,
        ),
        dmc.Text(
            "Position of points relatively to boxes",
            style=style.STACK_SUBSECTION_TITLE,
        ),
        dmc.Slider(
            id="sample-graph-pointpos",
            value=-1.8,
            color="teal",
            min=-2,
            max=2,
            step=0.1,
            persistence=True,
            persisted_props=["value"],
            persistence_type="session",
            mb=35,
        ),
        dmc.Text(
            "Spreading of displayed points (jitter)",
            style=style.STACK_SUBSECTION_TITLE,
        ),
        dmc.Slider(
            id="sample-graph-jitter",
            value=0.3,
            color="teal",
            min=0,
            max=1,
            step=0.1,
            persistence=True,
            persisted_props=["value"],
            persistence_type="session",
            mb=35,
        ),
    ],
    align="left",
    gap="xl",
)


sample_sidebar = dmc.Accordion(
    value="sample_selection",
    children=[
        dmc.AccordionItem(
            [
                dmc.AccordionControl("Sample selection"),
                dmc.AccordionPanel(sample_selection_stack),
            ],
            value="sample_selection",
        ),
        dmc.AccordionItem(
            [
                dmc.AccordionControl(
                    "Plot customisation",
                    id="sample_plot_customisation_accordion_control",
                ),
                dmc.AccordionPanel(sample_graph_plot_type_stack),
            ],
            value="sample_plot_customisation",
        ),
        dmc.AccordionItem(
            [
                dmc.AccordionControl(
                    "Boxplot customisation",
                    id="boxplot_customisation_accordion_control",
                ),
                dmc.AccordionPanel(boxplot_customisation_stack),
            ],
            value="boxplot_customisation",
        ),
    ],
    id="sidebar-samples-items",
    style={"marginTop": "20px"},
)
