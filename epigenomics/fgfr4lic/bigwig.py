"""Remote bigWig reader that fetches only the byte ranges a query needs.

ENCODE serves bigWigs behind presigned S3 redirects that pyBigWig's libcurl does
not follow, and the files are too large to download whole. The reader finds the
overlapping blocks in the R-tree index, fetches them with HTTP range requests
and decodes them. Format: Kent WJ et al., *Bioinformatics* 26:2204-2207 (2010),
doi:10.1093/bioinformatics/btq351.

    bw = RemoteBigWig(encode_bigwig_url("ENCFF361QGP"))
    values = bw.values("chr5", 177_060_000, 177_140_000, nbins=2000)
"""
import struct
import zlib

import numpy as np
import requests

BIGWIG_MAGIC = 0x888FFC26
BPLUSTREE_MAGIC = 0x78CA8C91

#: Blocks closer than this are fetched in one range request.
COALESCE_GAP_BYTES = 65_536


class RemoteBigWig:
    """Read intervals out of a bigWig over HTTP without downloading the file.

    Parameters
    ----------
    url : str
        Address of the bigWig. The server must honour Range requests.
    session : requests.Session, optional
        Pass one in to share a connection pool across many files.
    timeout : int
        Per-request timeout in seconds.
    """

    def __init__(self, url, session=None, timeout=120):
        self.url = url
        self.session = session or requests.Session()
        self.timeout = timeout
        self._cache = {}
        self._read_header()
        self._read_chroms()

    # -- byte access ------------------------------------------------------

    def _get(self, offset, size):
        """Fetch ``size`` bytes at ``offset``, from cache where possible."""
        key = (offset, size)
        if key in self._cache:
            return self._cache[key]
        response = self.session.get(
            self.url,
            headers={"Range": f"bytes={offset}-{offset + size - 1}"},
            timeout=self.timeout,
            allow_redirects=True,
        )
        if response.status_code not in (200, 206):
            raise RuntimeError(
                f"range request failed: HTTP {response.status_code} for {self.url}"
            )
        payload = response.content
        if len(self._cache) < 512:
            self._cache[key] = payload
        return payload

    # -- header and chromosome names --------------------------------------

    def _read_header(self):
        header = self._get(0, 64)
        magic = struct.unpack("<I", header[:4])[0]
        if magic != BIGWIG_MAGIC:
            raise RuntimeError(
                f"not a bigWig (magic 0x{magic:08X}); if this is a bigBed use "
                f"fgfr4lic.bigbed.RemoteBigBed"
            )
        (
            _,
            self.version,
            self.zoom_levels,
            self.chrom_tree_offset,
            self.full_data_offset,
            self.full_index_offset,
            _,
            _,
            _,
            self.total_summary_offset,
            self.uncompress_buf_size,
            _,
        ) = struct.unpack("<IHHQQQHHQQIQ", header[:64])

    def _read_chroms(self):
        head = self._get(self.chrom_tree_offset, 32)
        magic, _block_size, key_size, _val_size, _item_count, _ = struct.unpack(
            "<IIIIQQ", head
        )
        if magic != BPLUSTREE_MAGIC:
            raise RuntimeError("bad chromosome B+ tree magic")
        self.key_size = key_size
        self.chroms = {}
        self._walk_bplustree(self.chrom_tree_offset + 32)

    def _walk_bplustree(self, offset):
        """Fill ``self.chroms`` with name -> (id, length) from the B+ tree."""
        is_leaf, _, count = struct.unpack("<BBH", self._get(offset, 4))
        stride = self.key_size + 8
        body = self._get(offset + 4, count * stride)
        if is_leaf:
            for i in range(count):
                p = i * stride
                name = body[p:p + self.key_size].rstrip(b"\x00").decode()
                chrom_id, chrom_size = struct.unpack(
                    "<II", body[p + self.key_size:p + stride]
                )
                self.chroms[name] = (chrom_id, chrom_size)
        else:
            for i in range(count):
                p = i * stride
                child = struct.unpack("<Q", body[p + self.key_size:p + stride])[0]
                self._walk_bplustree(child)

    def _resolve_chrom(self, chrom):
        """Accept 'chr5' or '5', whichever naming the file uses."""
        if chrom in self.chroms:
            return chrom
        alternate = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
        if alternate in self.chroms:
            return alternate
        raise KeyError(f"{chrom} not in {self.url}")

    # -- R-tree lookup ----------------------------------------------------

    def _overlapping_blocks(self, chrom_id, start, end):
        """Offsets and sizes of the data blocks overlapping the query."""
        blocks = []
        stack = [self.full_index_offset + 48]   # 48-byte R-tree header
        while stack:
            offset = stack.pop()
            is_leaf, _, count = struct.unpack("<BBH", self._get(offset, 4))
            item_size = 32 if is_leaf else 24
            body = self._get(offset + 4, count * item_size)
            for i in range(count):
                p = i * item_size
                start_chrom, start_base, end_chrom, end_base = struct.unpack(
                    "<IIII", body[p:p + 16]
                )
                starts_before_query_end = not (
                    start_chrom > chrom_id
                    or (start_chrom == chrom_id and start_base >= end)
                )
                ends_after_query_start = not (
                    end_chrom < chrom_id
                    or (end_chrom == chrom_id and end_base <= start)
                )
                if not (starts_before_query_end and ends_after_query_start):
                    continue
                if is_leaf:
                    blocks.append(struct.unpack("<QQ", body[p + 16:p + 32]))
                else:
                    stack.append(struct.unpack("<Q", body[p + 16:p + 24])[0])
        return sorted(blocks)

    def _fetch_blocks(self, blocks):
        """Fetch every block, coalescing neighbours into single requests."""
        if not blocks:
            return {}
        runs = []
        run_offset, run_size = blocks[0]
        for offset, size in blocks[1:]:
            if offset - (run_offset + run_size) <= COALESCE_GAP_BYTES:
                run_size = offset + size - run_offset
            else:
                runs.append((run_offset, run_size))
                run_offset, run_size = offset, size
        runs.append((run_offset, run_size))
        return {offset: self._get(offset, size) for offset, size in runs}

    # -- public interface -------------------------------------------------

    def values(self, chrom, start, end, nbins=None):
        """Per-base values over ``[start, end)``, NaN where the file has no data.

        ``nbins`` returns the NaN-ignoring mean of that many equal bins; an empty
        bin stays NaN.
        """
        chrom = self._resolve_chrom(chrom)
        chrom_id, chrom_size = self.chroms[chrom]
        end = min(end, chrom_size)
        values = np.full(end - start, np.nan, dtype=np.float64)

        blocks = self._overlapping_blocks(chrom_id, start, end)
        buffers = self._fetch_blocks(blocks)
        for offset, size in blocks:
            run_offset = max(o for o in buffers if o <= offset)
            raw = buffers[run_offset][offset - run_offset:offset - run_offset + size]
            if self.uncompress_buf_size > 0:
                raw = zlib.decompress(raw)
            (block_chrom, block_start, _block_end, step, span,
             block_type, _, count) = struct.unpack("<IIIIIBBH", raw[:24])
            if block_chrom != chrom_id:
                continue
            body = raw[24:]
            if block_type == 1:                      # bedGraph
                for i in range(count):
                    item_start, item_end, value = struct.unpack(
                        "<IIf", body[i * 12:i * 12 + 12]
                    )
                    lo, hi = max(item_start, start), min(item_end, end)
                    if hi > lo:
                        values[lo - start:hi - start] = value
            elif block_type == 2:                    # varStep
                for i in range(count):
                    item_start, value = struct.unpack("<If", body[i * 8:i * 8 + 8])
                    lo, hi = max(item_start, start), min(item_start + span, end)
                    if hi > lo:
                        values[lo - start:hi - start] = value
            elif block_type == 3:                    # fixedStep
                for i in range(count):
                    value = struct.unpack("<f", body[i * 4:i * 4 + 4])[0]
                    item_start = block_start + i * step
                    lo, hi = max(item_start, start), min(item_start + span, end)
                    if hi > lo:
                        values[lo - start:hi - start] = value
        return _bin_mean(values, nbins)


def _bin_mean(values, nbins):
    """Mean of each of ``nbins`` equal bins; NaN where a bin holds no data."""
    if not nbins:
        return values
    edges = np.linspace(0, len(values), nbins + 1).astype(int)
    out = np.full(nbins, np.nan)
    for i in range(nbins):
        segment = values[edges[i]:edges[i + 1]]
        segment = segment[~np.isnan(segment)]
        if segment.size:
            out[i] = segment.mean()
    return out


def encode_bigwig_url(accession):
    """Download address for an ENCODE bigWig, e.g. ``ENCFF361QGP``."""
    return (
        f"https://www.encodeproject.org/files/{accession}"
        f"/@@download/{accession}.bigWig"
    )
