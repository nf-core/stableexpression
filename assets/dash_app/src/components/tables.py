import dash_ag_grid as dag
from src.utils import style
from src.utils.data_management import DataManager

data_manager = DataManager()

NB_GENES_SELECTED_DEFAULT = 10

row_data = data_manager.get_table_raw_data()

def get_header_name(col: str) -> str:
    """Get the header name for a column."""
    return (
        col
        .replace("_", " ")
        .capitalize()
        .replace(".rnaseq", " [RNA-seq]")
        .replace(".microarray", " [Microarray]")
    )

column_defs = [
    {"field": col, "headerName": get_header_name(col)}
    for col in data_manager.all_genes_stat_df.columns
]

all_genes_stats_table = dag.AgGrid(
    rowData=row_data,
    columnDefs=column_defs,
    # columnSizeOptions=dict(skipHeader=False),
    # columnSize="autoSizetoFit",
    defaultColDef={
        "filter": True,
        "resizable": True,
        "editable": False,
        "sortable": True,
    },
    dashGridOptions={
        "pagination": True,
        "paginationAutoPageSize": True,
        "enableCellTextSelection": True,
        "ensureDomOrder": True,
        "animateRows": False,
        "rowSelection": {
            "mode": "multiRow",
            "selectAll": "currentPage", # to avoid having all genes at once in the graphs
        },
        "headerCheckboxSelection": True,
        "getRowId": "params.data.gene_id",
        "theme": {
            "function": (
                "themeQuartz.withParams({"
                "backgroundColor: 'var(--mantine-color-body)', "
                "foregroundColor: 'var(--mantine-color-text)', "
                "accentColor: 'var(--mantine-primary-color-filled)', "
                "fontFamily: 'var(--mantine-font-family)', "
                "headerFontWeight: 'bold'"
                "})"
            ),
        },
    },
    # selectedRows=default_selected_rows,
    style=style.AG_GRID,
    # persistence=True,
    # persistence_type="session",
    # persisted_props=["selectedRows"],
    id="gene-stats-table",
)
