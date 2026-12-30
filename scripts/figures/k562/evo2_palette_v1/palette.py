"""FOODIE colour roles informed by Brixi et al., Nature (2026), Figs. 2, 3, 6.

Sampled from the published PDF rendered in RGB with Poppler. Additional tones
separate small symbols, nucleotide letters and thin tracks at print size.
"""
from matplotlib.colors import LinearSegmentedColormap

BLACK = "#111111"
DARK_GREY = "#373E48"
MID_GREY = "#798490"
LIGHT_GREY = "#DDE2E6"
HAIRLINE = "#E8EBEF"
PANEL_BG = "#F7F9FC"
BLUE = "#0066CC"       # FOODIE, primary estimates
NAVY = "#003380"       # gene models, FINEMAP
SKY = "#8CD4F0"        # shared partition, secondary fills
STEEL = "#2E7EBC"      # ChIP outlines and companion motifs
CORAL = "#DE8787"      # comparison or highlighted group
ROSE = "#BD5057"       # small markers and narrow intervals
ERYTH_BG = "#EDF4FC"
QC_MAP = LinearSegmentedColormap.from_list(
    "coverage", ["#F6FAFE", "#C7E4F7", "#68AFD7", "#1B75BB", NAVY], N=512
)
ENRICHMENT_MAP = LinearSegmentedColormap.from_list(
    "enrichment", ["#923344", CORAL, "#F8CBCA", "#FCFCFD", "#B9E0F5",
                   "#428FD0", NAVY], N=513
).with_extremes(bad="#D1D4D9")

DNA_SOFT = {
    "A": ("#DAF2FA", "#075672"),
    "C": ("#DBE7FD", NAVY),
    "G": ("#FFF0D4", "#774600"),
    "T": ("#FBE2E2", "#872838"),
    "N": ("#F2F4F6", DARK_GREY),
}
DNA_SOLID = {"A": "#48B4D6", "C": BLUE, "G": "#E59A29", "T": ROSE, "N": DARK_GREY}
DNA_INK = {"A": BLACK, "C": "white", "G": BLACK, "T": "white", "N": "white"}
