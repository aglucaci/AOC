"""Method-specific parsers that turn HyPhy JSON into AOC tables.

Each parser takes the already-loaded JSON ``dict`` and returns a DataFrame,
so it can be tested on fixtures without files or HyPhy. Original JSON files
are never modified.
"""

from .absrel import absrel_table
from .busted_mh import busted_mh_table, count_busteds_mh_branches
from .cfel import cfel_table
from .common import hyphy_headers, hyphy_mle_content, is_skipped
from .relax import relax_table
from .sites import fel_site_table, meme_site_table

__all__ = [
    "absrel_table",
    "busted_mh_table",
    "cfel_table",
    "count_busteds_mh_branches",
    "fel_site_table",
    "hyphy_headers",
    "hyphy_mle_content",
    "is_skipped",
    "meme_site_table",
    "relax_table",
]
