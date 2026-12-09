"""Remote bigBed reader, and the bedMethyl accessor used for all methylation values.

Methylation is read from the bedMethyl (bigBed), never from the WGBS signal
bigWig. Over a gene desert in a left ventricle the bigWig returns about 0.07 and
the bedMethyl 0.90, against an expected ~0.8. Each fetch script checks its values
against a gene-desert control.

ENCODE bedMethyl is bed9+2: after chrom, start and end come name, score, strand,
thickStart, thickEnd, itemRgb, readCount and percentMeth.
"""
import struct
import zlib

import numpy as np

from .bigwig import RemoteBigWig

BIGBED_MAGIC = 0x8789F2EB


class RemoteBigBed(RemoteBigWig):
    """Read BED records out of a remote bigBed."""

    def _read_header(self):
        header = self._get(0, 64)
        magic = struct.unpack("<I", header[:4])[0]
        if magic != BIGBED_MAGIC:
            raise RuntimeError(
                f"not a bigBed (magic 0x{magic:08X}); if this is a bigWig use "
                f"fgfr4lic.bigwig.RemoteBigWig"
            )
        (
            _,
            self.version,
            self.zoom_levels,
            self.chrom_tree_offset,
            self.full_data_offset,
            self.full_index_offset,
            self.field_count,
            self.defined_field_count,
            self.autosql_offset,
            self.total_summary_offset,
            self.uncompress_buf_size,
            _,
        ) = struct.unpack("<IHHQQQHHQQIQ", header[:64])

    def entries(self, chrom, start, end):
        """Records overlapping ``[start, end)`` as (start, end, [fields after end])."""
        chrom = self._resolve_chrom(chrom)
        chrom_id, chrom_size = self.chroms[chrom]
        end = min(end, chrom_size)

        records = []
        for offset, size in self._overlapping_blocks(chrom_id, start, end):
            raw = self._get(offset, size)
            if self.uncompress_buf_size > 0:
                raw = zlib.decompress(raw)
            position, length = 0, len(raw)
            while position + 12 <= length:
                record_chrom, record_start, record_end = struct.unpack(
                    "<III", raw[position:position + 12]
                )
                position += 12
                terminator = raw.find(b"\x00", position)
                if terminator < 0:
                    break
                rest = raw[position:terminator].decode("utf-8", "replace")
                position = terminator + 1
                if record_chrom == chrom_id and record_end > start and record_start < end:
                    records.append(
                        (record_start, record_end, rest.split("\t") if rest else [])
                    )
        records.sort(key=lambda r: r[0])
        return records

    def methylation(self, chrom, start, end, min_cov=1):
        """CpG methylation from an ENCODE bedMethyl.

        Returns ``(positions, fraction_methylated, read_counts)`` as arrays.

        CpGs with fewer than ``min_cov`` reads are dropped, not counted as zero.
        The fetch scripts use ``min_cov=3``.
        """
        positions, fractions, coverage = [], [], []
        for record_start, _record_end, fields in self.entries(chrom, start, end):
            if len(fields) < 8:
                continue
            try:
                reads = int(fields[6])
                percent = float(fields[7])
            except (ValueError, IndexError):
                continue
            if reads < min_cov:
                continue
            positions.append(record_start)
            fractions.append(percent / 100.0)
            coverage.append(reads)
        return np.array(positions), np.array(fractions), np.array(coverage)


def encode_bigbed_url(accession):
    """Download address for an ENCODE bigBed, e.g. ``ENCFF666PDE``."""
    return (
        f"https://www.encodeproject.org/files/{accession}"
        f"/@@download/{accession}.bigBed"
    )
