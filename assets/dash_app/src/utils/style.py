LAYOUT = {
    #"backgroundColor": "#f4f4f4",
    "left": "0px",
    "top": "0px",
    "position": "absolute",
    "width": "100%",
    "height": "100%",
}

HEADER_HEIGHT = "5em"

TAB = {
    "position": "fixed",
    "top": 0,
    "left": 10,
    "right": 0,
    "width": "100%",
    "height": "100%",
    #'zIndex': '1001',
}

HEADER_TABLIST = {
    "position": "fixed",
    "top": 0,
    "left": 10,
    "right": 0,
    "width": "60%",
    "height": HEADER_HEIGHT,
    #"backgroundColor": "white",
    #'zIndex': '1001'
}

HEADER_TABLIST_ITEM = {
    #'width': '15vh',
    # "text-align": "center",
    "paddingRight": "20px",
    #'paddingTop': '26px',
    #'paddingBottom': '26px',
    #'width': LEFT_SIDEBAR_WIDTH
}

TABS_PANEL = {
    "margin-top": HEADER_HEIGHT,
    "height": f"calc(100% - {HEADER_HEIGHT})",
}

CARD = {
    'paddingLeft' : '10px',
    'marginTop' : '6em',
    'marginLeft' : '10px',
    'marginRight' : '25px',
    'height': 'calc(100vh - 110px)',
    #'width': 'calc(100% - 20px)',
    #'overflowY': 'auto'
}

CARD_SECTION = {
    "width": "100%"
}


SETTINGS_BUTTON = {
    "right": "20px",
}

SIDEBAR_WIDTH = "15em"

SIDEBAR = {
    "position": "fixed",
    "top": HEADER_HEIGHT,
    "bottom": 0,
    "width": SIDEBAR_WIDTH,
    "height": "100vh",
    "alignItems": "center",
}


DROPDOWN = {"marginTop": "10px", "paddingLeft": "4.2em", "paddingRight": "4.5em"}

STACK_SUBSECTION_TITLE = {"marginBottom": "-20px"}

AG_GRID = {
    "height": "calc(100% - 15px)",
    "top": HEADER_HEIGHT,
    "paddingTop": "10px",
    "paddingRight": "35px",
    "marginLeft": "10px",
}

GRAPH = {
    #"width": "calc(100% - 10px)",
    "height": "53em",
    "top": HEADER_HEIGHT,
    "marginLeft": "0px",
    "marginRight": "0em",
    "marginTop": "2px",
    "marginBottom": "3px",
    "display": "none",
}

SCHEME_TO_LAYOUT_TEMPLATE = {
    "light": "plotly",
    "dark": "mantine_dark",
}

SCHEME_TO_AG_GRID_THEME = {
    "light": "ag-theme-alpine",
    "dark": "ag-theme-alpine-dark",
}
