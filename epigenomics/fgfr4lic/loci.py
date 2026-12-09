"""Coordinates shared by all scripts: windows, gene anchors, elements, controls.

Human coordinates are GRCh38 (hg38) and mouse coordinates are mm10. Mouse element
windows are not lifted over: each is placed at the human element's offset from
its gene's TSS, applied to the mouse TSS. The promoter orthologue reads
0.037-0.093 methylation in all 15 mouse samples.
"""
import pandas as pd

from .paths import CONFIG

# -- windows plotted ------------------------------------------------------

#: The FGFR4 locus window; includes the NSD1 start site (177.1338 Mb).
FGFR4_WINDOW = ("chr5", 177_060_000, 177_140_000)

#: The PTH1R locus window.
PTH1R_WINDOW = ("chr3", 46_840_000, 46_925_000)

#: The mouse Fgfr4 window, mm10.
MOUSE_FGFR4_WINDOW = ("chr13", 55_110_000, 55_200_000)

#: Bins per signal track (40 bp over the 80 kb FGFR4 window).
NBINS = 2000

# -- gene anchors ---------------------------------------------------------

#: MANE Select TSSs, used for offsets.
FGFR4_TSS = 177_086_915          # GRCh38, + strand
FGFR4_MANE_TRANSCRIPT_END = 177_098_144
MOUSE_FGFR4_TSS = 55_152_817     # mm10, + strand, RefSeq NM_008011

#: hg19 to hg38 offset, from coordinate pairs given in both assemblies (Sen et
#: al. 2025). Valid at this locus only.
HG19_TO_HG38_CHR5_OFFSET = 572_999

# -- controls -------------------------------------------------------------

#: Gene desert for checking methylome scale; a somatic methylome reads near 0.8.
GENE_DESERT = ("chr5", 176_500_000, 176_520_000)
MOUSE_GENE_DESERT = ("chr13", 55_400_000, 55_500_000)

# -- elements -------------------------------------------------------------

#: The three elements that pass the selection criteria at FGFR4.
SELECTED_ELEMENTS = ("X5", "E7", "E8")


def elements(locus):
    """Element definitions for ``"FGFR4"`` or ``"PTH1R"`` as a DataFrame.

    Columns and annotation sources are documented in ``config/README.md``.
    """
    path = CONFIG / f"elements_{locus.lower()}.tsv"
    if not path.exists():
        raise FileNotFoundError(
            f"{path} is missing; it is part of the repository, not generated"
        )
    return pd.read_csv(path, sep="\t")


def element_spans(locus, names=None):
    """``{element_name: (start, end)}`` for a locus, optionally a subset."""
    table = elements(locus)
    if names is not None:
        table = table[table.element.isin(names)]
    return {r.element: (int(r.start), int(r.end)) for _, r in table.iterrows()}


def mouse_offset_window(human_start, human_end,
                        human_tss=FGFR4_TSS, mouse_tss=MOUSE_FGFR4_TSS):
    """Mouse (start, end) at the human element's offset from its TSS."""
    return (mouse_tss + (human_start - human_tss),
            mouse_tss + (human_end - human_tss))


def hg19_to_hg38(position):
    """hg38 coordinate for an hg19 chr5 position at this locus only."""
    return position + HG19_TO_HG38_CHR5_OFFSET
