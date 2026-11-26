import dash
import logging
import socket

import dash_mantine_components as dmc
from dash_extensions.enrich import (
    DashProxy,
    ServersideOutputTransform,
    BlockingCallbackTransform,
    html,
)
from src.callbacks import genes, samples
from src.components import stores, tooltips, top
from src.utils import config, style

DEBUG = True

# -------------------- SETUP LOGGING --------------------

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

# -------------------- SETTING REACT VERSION --------------------

dash._dash_renderer._set_react_version("19.2.4")

# -------------------- APP --------------------

app = DashProxy(
    __name__,
    title=config.APP_TITLE,
    prevent_initial_callbacks="initial_duplicate",
    suppress_callback_exceptions=(not DEBUG),
    update_title=config.UPDATE_TITLE,
    external_stylesheets=[dmc.styles.ALL],
    transforms=[ServersideOutputTransform(), BlockingCallbackTransform(timeout=1)],
)

# -------------------- LAYOUT --------------------

dmc.add_figure_templates()


def serve_layout() -> dmc.MantineProvider:
    """Return the layout of the app."""
    return dmc.MantineProvider(
        children=[
            html.Div(
                [
                    top.header,
                    *stores.stores_to_load,
                    *tooltips.tooltips_to_load,
                ],
                id="layout",
                style=style.LAYOUT,
            ),
        ],
    )


app.layout = serve_layout

# -------------------- IMPORTING CALLBACKS --------------------

genes.register_callbacks(app)
samples.register_callbacks(app)

# -------------------- LAUNCH SERVER --------------------


def find_port(port: int) -> int:
    """Find a port not in use starting at given port."""
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        if s.connect_ex(("localhost", port)) == 0:
            return find_port(port=port + 1)
        return port


if __name__ == "__main__":
    logger.info("Running server")
    # setting prune_errors to False avoids error message pruning
    # in order to get original tracebacks
    # (very useful for debugging)
    prune_errors = not DEBUG
    app.run(
        debug=DEBUG,
        host=config.HOST,
        port=find_port(port=config.PLOTLY_APP_PORT),
        dev_tools_prune_errors=prune_errors,
    )
