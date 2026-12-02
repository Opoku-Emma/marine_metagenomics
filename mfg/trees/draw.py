"""Draw a tree as its circular figure, <out_base>_circular.svg/.pdf.
The vertical layout was removed (D69); the file name keeps its _circular suffix."""

from mfg.trees.circular import plot_circular
from mfg.trees.model import Layout


## === START: Draw === ##
def plot_tree(root, figure, out_base):
    """Draw the tree as <out_base>_circular.svg/.pdf and return its layout (None for an empty tree)."""
    if not root.children:
        return None
    layout = Layout(root)
    plot_circular(layout, figure, f"{out_base}_circular")
    return layout
## === END: Draw === ##
