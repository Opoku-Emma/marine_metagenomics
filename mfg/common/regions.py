"""Ocean regions and basins from coordinates, shared by the site map, the review trees and the summary figures.
Regions split basins by hemisphere; basins merge them (D43)."""

## === START: Regions === ##
BASINS = ("Atlantic", "Pacific", "Indian", "Southern", "Arctic", "Mediterranean")
REGION_TO_BASIN = {
    "North Atlantic": "Atlantic", "South Atlantic": "Atlantic",
    "North Pacific": "Pacific", "South Pacific": "Pacific",
    "Indian Ocean": "Indian", "Southern Ocean": "Southern", "Arctic Ocean": "Arctic",
    "Mediterranean & Black Sea": "Mediterranean",
}


def assign_region(lat: float, lon: float) -> str:
    """Ocean region from coordinates (ENA country names span oceans); marginal seas join their parent ocean."""
    if lat >= 66:
        return "Arctic Ocean"
    if lat <= -60:
        return "Southern Ocean"
    # Mediterranean and Black Sea.
    if 30 <= lat <= 47 and -6 <= lon <= 42:
        return "Mediterranean & Black Sea"
    # Red Sea, Persian Gulf and Arabian Sea.
    if 12 <= lat <= 31 and 32 <= lon <= 60:
        return "Indian Ocean"
    # The main basin, from Africa to Sumatra.
    if -60 < lat < 30 and 20 <= lon < 100:
        return "Indian Ocean"
    # South of the Indonesian arc: the seas off Australia's north, west and south coasts, to Tasmania.
    if lat < -8 and 100 <= lon <= 146:
        return "Indian Ocean"

    # The Pacific/Atlantic line follows the Americas: Panama north of 8 N, the Andes south of it.
    if lon >= 100 or lon < -100:
        pacific = True
    elif lat >= 18:
        pacific = False
    elif lat >= 8:
        pacific = lon < -84
    else:
        pacific = lon < -70

    hemisphere = "North" if lat >= 0 else "South"
    return f"{hemisphere} {'Pacific' if pacific else 'Atlantic'}"


def basin(lat: float, lon: float) -> str:
    """Ocean basin (BASINS) from coordinates."""
    return REGION_TO_BASIN[assign_region(lat, lon)]
## === END: Regions === ##
