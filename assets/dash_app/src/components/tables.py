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
        "rowSelection": {"mode": "multiRow"},
        "headerCheckboxSelection": False,
        "getRowId": "params.data.gene_id",
        "theme": {
            "function": (
                "themeQuartz.withParams({"
                "backgroundColor: 'var(--bs-body-bg)', "
                "foregroundColor: 'var(--bs-body-color)', "
                "accentColor: 'var(--bs-primary)', "
                "borderColor: 'rgba(173,181,189, 0.40)', "
                "rowHoverColor: 'rgba(var(--bs-primary-rgb), 0.1)', "
                "columnHoverColor: 'rgba(var(--bs-primary-rgb), 0.1)', "
                "fontFamily: 'var(--bs-font-family)', "
                "headerFontWeight: 'bold', "
                "headerBackgroundColor: 'rgba(173,181,189, 0.20)', "
                "selectedRowBackgroundColor: 'rgba(var(--bs-primary-rgb), 0.3)', "
                "inputFocusBorder: 'rgba(var(--bs-primary-rgb), 0.4)', "
                "rangeSelectionBackgroundColor: 'rgba(var(--bs-primary-rgb), 0.2)', "
                "columnBorder: 'rgba(173,181,189, 0.20)', "
                "oddRowBackgroundColor: 'rgba(173,181,189, 0.05)', "
                "chromeBackgroundColor: 'var(--bs-body-bg)', "
                "invalidColor: 'var(--bs-form-invalid-color)', "
                "checkboxCheckedShapeColor: 'var(--bs-body-bg)', "
                "checkboxUncheckedBorderColor: 'var(--bs-body-color)', "
                "tooltipBackgroundColor: 'var(--bs-body-bg)'"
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
