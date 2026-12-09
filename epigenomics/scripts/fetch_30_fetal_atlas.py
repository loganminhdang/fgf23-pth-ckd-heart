"""Derive the FGFR4 E8 fetal-atlas tables from the Human Development Multiome Atlas (HDMA).

Source: Liu, Jessa et al., Nature 2026, doi 10.1038/s41586-026-10326-9. Per-cluster
ATAC signal bigWigs, narrowPeak files and ABC loops come from the HDMA track hub
(S3). Per-sample RNA matrices, ATAC fragment files and the per-cell cluster table
come from Zenodo (records 15014659 muscle, 15014535 heart, 17427146 cell metadata).
Only muscle and heart clusters are used for signal, RNA and fragments.

Writes five tables to ``DERIVED`` (steps in docs/DERIVED_TABLES_fetal_atlas_proteomics.md):

  hdma_FGFR4_E8_accessibility_vs_expression.tsv  per cluster: ATAC signal (max and
      mean) at the FGFR4 promoter, E7, E8 and E16, local background, peak and ABC
      calls at E8, FGFR4 and FGFR1 pseudobulk RNA, and donor shares.
  hdma_FGFR4_E8_by_cluster_donor.tsv  per donor sample and cluster: fragment counts
      in the chr5 window and at the elements, FGFR4 UMIs and total UMIs.
  T1_cluster_scale.tsv  per cluster, the 99th percentile of 1-kb mean signal over 2 Mb.
  T1_fgfr4_locus_signal_25bp.tsv  mean signal in 25-bp bins over chr5:177,070,000-177,125,000.
  T1_genes_refseq_select.tsv  exons of the RefSeq Select genes in that window (UCSC hg38).

Downloads go under RAW/hdma (about 15 GB of bigWigs, 10 GB of RNA matrices that
are streamed and reduced, a few hundred MB of fragment windows) and are reused.
Needs numpy, pandas and pyBigWig.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

import gzip
import io
import json
import os
import re
import struct
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyBigWig

from fgfr4lic.paths import DERIVED, RAW, bootstrap

bootstrap()

# --- Constants ---
HUB_URL = "https://human-dev-multiome-atlas.s3.amazonaws.com/tracks/HDMA_trackhub.json"
ZENODO_API = "https://zenodo.org/api/records/"
REC_MUSCLE = "15014659"      # Zenodo: fetal skeletal muscle
REC_HEART = "15014535"       # Zenodo: fetal heart
REC_META = "17427146"        # Zenodo: per-cell metadata
META_URL = ZENODO_API + REC_META + "/files/per_cell_meta.csv/content"
UCSC_GENES_URL = ("https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqSelect;"
                  "chrom=chr5;start=177070000;end=177125000")

CHR = "chr5"
# Element coordinates (hg38) for signal and peak overlaps.
REG = {
    "promoter": (177_086_414, 177_087_414),   # FGFR4 promoter
    "E7": (177_094_178, 177_095_382),         # +7.9 kb, intragenic
    "E8": (177_098_065, 177_099_368),         # 3' end of FGFR4 (E8)
    "E16": (177_116_211, 177_117_879),        # +30 kb
}
# Windows for per-donor fragment counts; the promoter is 2 kb here.
REG_FRAG = {
    "E8": (177_098_065, 177_099_368),
    "promoter": (177_085_915, 177_087_915),
    "E7": (177_094_178, 177_095_382),
    "E16": (177_116_211, 177_117_879),
}
BG_START, BG_END, BG_BINS = 176_100_000, 178_100_000, 2000   # local background: 2 Mb in 1-kb bins
FGFR4_TSS = 177_086_871          # FGFR4 TSS, the anchor of the ABC E8 -> FGFR4 loop
LOCUS_START, LOCUS_END, LOCUS_BINS = 177_070_000, 177_125_000, 2200   # 25-bp bins
N_MUSCLE_CLUSTERS, N_HEART_CLUSTERS = 22, 16
MIN_DONOR_CELLS = 50             # cells a donor needs in a cluster to count in n_donors_50cells
# Genes extracted from every RNA matrix (first feature of each name).
GENES = ["FGFR4", "FGFR1", "FGFR2", "FGFR3", "KLB", "PAX7", "MYF5", "MYOD1", "MYOG", "MYH3", "MYH8",
         "TNNT2", "MYH6", "MYH7", "ACTA2", "MYH11", "COL1A1", "PDGFRA", "PECAM1", "GAPDH"]
ORGANS_WITH_SIGNAL = ("Muscle", "Heart")

HDMA = RAW / "hdma"
TRACKS = HDMA / "tracks"        # bigWigs, narrowPeak, ABC
RNA = HDMA / "rna"              # reduced RNA matrices, cell metadata
FRAG = HDMA / "fragwin"         # fragment windows chr5:176.1-178.1 Mb


# --- Download helpers ---
def _open(url, headers=None, timeout=600):
    req = urllib.request.Request(url, headers=dict(headers or {}, **{"User-Agent": "fgfr4lic-fetch"}))
    return urllib.request.urlopen(req, timeout=timeout)


def download(url, dest, headers=None):
    """Download url to dest through a .part file; skip when dest exists and is not empty."""
    dest = pathlib.Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    last = None
    for _ in range(3):
        try:
            with _open(url, headers) as r, open(part, "wb") as fh:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    fh.write(b)
            os.replace(part, dest)
            return dest
        except Exception as e:  # retry
            last = e
            time.sleep(5)
    raise RuntimeError(f"download failed: {url}: {last}")


def download_json(url, dest):
    return json.load(open(download(url, dest)))


# --- Track hub and per-cluster tracks ---
def load_hub():
    hub = download_json(HUB_URL, HDMA / "HDMA_trackhub.json")
    return pd.DataFrame([dict(organ=t["metadata"]["organ"], cluster=t["metadata"]["cluster"],
                              content=t["metadata"]["content"], url=t["url"])
                         for t in hub if t["metadata"]["organ"] != "global"])


def track_path(url):
    return TRACKS / url.split("/")[-1]


def download_tracks(tr):
    """Peaks and ABC loops of all clusters; signal bigWigs of muscle and heart clusters."""
    small = tr[tr.content.isin(["peaks", "abc_loops"])]
    big = tr[(tr.content == "signal_pval") & tr.organ.isin(ORGANS_WITH_SIGNAL)]
    urls = list(small.url) + list(big.url)
    with ThreadPoolExecutor(8) as ex:
        list(ex.map(lambda u: download(u, track_path(u)), urls))
    return big


# --- T1_* tables ---
def write_t1_tables(tr):
    files = [f"Muscle_c{i}.pval.signal.bw" for i in range(N_MUSCLE_CLUSTERS)] + \
            [f"Heart_c{i}.pval.signal.bw" for i in range(N_HEART_CLUSTERS)]
    label_map = {}
    for _, r in tr[(tr.content == "signal_pval") & tr.organ.isin(ORGANS_WITH_SIGNAL)].iterrows():
        label_map[r.url.split("/")[-1]] = r.cluster

    start, end = LOCUS_START, LOCUS_END
    bin_starts = list(range(start, end, 25))
    assert len(bin_starts) == LOCUS_BINS

    cols = {}
    scale_rows = []
    for fn in files:
        stem = fn.replace(".pval.signal.bw", "")
        b = pyBigWig.open(str(TRACKS / fn))
        v = b.stats(CHR, start, end, type="mean", nBins=LOCUS_BINS)
        v = [0.0 if x is None else float(x) for x in v]
        bg = b.stats(CHR, BG_START, BG_END, type="mean", nBins=BG_BINS)
        bg = [0.0 if x is None else float(x) for x in bg]
        bg_p99 = float(np.quantile(np.array(bg), 0.99))
        b.close()
        cols[stem] = [round(x, 4) for x in v]
        organ = stem.split("_")[0]
        scale_rows.append((stem, organ, label_map.get(fn), bg_p99))

    stems = list(cols.keys())
    with open(DERIVED / "T1_fgfr4_locus_signal_25bp.tsv", "w") as f:
        f.write("\t".join(["bin_start"] + stems) + "\n")
        for i, bs in enumerate(bin_starts):
            f.write("\t".join([str(bs)] + [str(cols[s][i]) for s in stems]) + "\n")

    with open(DERIVED / "T1_cluster_scale.tsv", "w") as f:
        f.write("file_stem\torgan\tcluster\tbg_p99\n")
        for stem, organ, cl, p in scale_rows:
            f.write(f"{stem}\t{organ}\t{cl}\t{p:.6f}\n")

    gj = download_json(UCSC_GENES_URL, HDMA / "ucsc_ncbiRefSeqSelect_chr5_177070000_177125000.json")
    rows = []
    for t in gj.get("ncbiRefSeqSelect", []):
        starts = [s for s in t["exonStarts"].split(",") if s]
        ends = [e for e in t["exonEnds"].split(",") if e]
        for s, e in zip(starts, ends):
            rows.append([t["name2"], t["name"], t["strand"], t["txStart"], t["txEnd"],
                         t["cdsStart"], t["cdsEnd"], s, e])
    with open(DERIVED / "T1_genes_refseq_select.tsv", "w") as f:
        f.write("gene\ttx\tstrand\ttxStart\ttxEnd\tcdsStart\tcdsEnd\texonStart\texonEnd\n")
        for r_ in rows:
            f.write("\t".join(str(x) for x in r_) + "\n")


# --- RNA: stream each matrix once, keeping GENES and per-cell totals ---
def zenodo_files():
    """{file name: url} for the RNA files and the fragment files of the muscle and heart records."""
    urls = {}
    for name, rid in (("muscle", REC_MUSCLE), ("heart", REC_HEART)):
        rec = download_json(ZENODO_API + rid, RNA / f"{name}.json")
        for f in rec["files"]:
            urls[f["key"]] = f["links"]["self"]
    return urls


def rna_samples(urls):
    return sorted({k.split(".")[0] for k in urls if "fragments" not in k})


def extract_rna_sample(s, urls):
    """Write <s>.targets.tsv (feature, cell, count of GENES), <s>.totals.tsv and <s>.info.json."""
    info_f = RNA / f"{s}.info.json"
    if info_f.exists():
        return s
    for ext in ("features.tsv.gz", "barcodes.tsv.gz"):
        download(urls[f"{s}.{ext}"], RNA / f"{s}.{ext}")
    feats = [l.rstrip("\n").split("\t") for l in gzip.open(RNA / f"{s}.features.tsv.gz", "rt")]
    nf = len(feats)
    idx = {}
    for i, f in enumerate(feats):
        if f[1] in GENES and f[1] not in idx.values():
            idx[i + 1] = f[1]
    sel = np.array(sorted(idx), dtype=np.int64)
    last = None
    for _ in range(3):
        try:
            with _open(urls[f"{s}.matrix.mtx.gz"]) as resp:
                gz = gzip.GzipFile(fileobj=resp)
                reader = pd.read_csv(gz, sep=r"\s+", header=None, comment="%", names=["r", "c", "v"],
                                     dtype=np.int64, chunksize=20_000_000)
                hdr = None
                tot = None
                tg = []
                for ch in reader:
                    if hdr is None:   # header line: n_features n_cells n_entries
                        hdr = [str(x) for x in ch.iloc[0].tolist()]
                        ch = ch.iloc[1:]
                        tot = np.zeros(int(hdr[1]) + 1)
                    tot += np.bincount(ch.c.values, weights=ch.v.values, minlength=len(tot))
                    tg.append(ch[np.isin(ch.r.values, sel)])
            break
        except Exception as e:
            last = e
    else:
        raise RuntimeError(f"{s}: matrix streaming failed: {last}")
    tg = pd.concat(tg)
    tg.to_csv(RNA / f"{s}.targets.tsv", sep="\t", header=False, index=False)
    nz = np.nonzero(tot)[0]
    pd.DataFrame({"c": nz, "t": tot[nz].astype(np.int64)}).to_csv(RNA / f"{s}.totals.tsv", sep="\t", header=False, index=False)
    json.dump({"nfeat": nf, "hdr": hdr, "idx": idx}, open(info_f, "w"))
    return s


def load_cell_meta():
    download(META_URL, RNA / "per_cell_meta.csv")
    meta = pd.read_csv(RNA / "per_cell_meta.csv")
    meta[["sample", "bc"]] = meta.cb.str.split("#", n=1, expand=True)
    return meta[meta.organ_code.isin(["MU", "HT"])]


def expression_tables(samples, meta):
    """Per-cluster expression table E and per cluster-by-sample FGFR4 table S."""
    frames = []
    for s in samples:
        info = json.load(open(RNA / f"{s}.info.json"))
        idx = {int(k): v for k, v in info["idx"].items()}
        bcs = [l.strip() for l in gzip.open(RNA / f"{s}.barcodes.tsv.gz", "rt")]
        n = len(bcs)
        tot = np.zeros(n + 1)
        t = pd.read_csv(RNA / f"{s}.totals.tsv", sep="\t", header=None, names=["c", "t"])
        tot[t.c.values] = t.t.values
        d = pd.DataFrame({"bc": bcs, "total": tot[1:]})
        x = pd.read_csv(RNA / f"{s}.targets.tsv", sep="\t", header=None, names=["r", "c", "v"])
        x["g"] = x.r.map(idx)
        w = x.pivot_table(index="c", columns="g", values="v", aggfunc="sum").reindex(range(1, n + 1)).fillna(0)
        for g in GENES:
            d[g] = w[g].values if g in w else 0
        ms = meta[meta["sample"] == s]
        d = d.merge(ms[["bc", "Cluster", "organ_code"]], on="bc")
        d["sample"] = s
        frames.append(d)
    D = pd.concat(frames)
    D["pcw"] = D["sample"].str.extract(r"PCW(\d+)").astype(int)

    rows = []
    for (o, cl), gr in D.groupby(["organ_code", "Cluster"]):
        n = len(gr)
        T = gr.total.values
        for g in GENES:
            v = gr[g].values
            rows.append(dict(n_cells=n, gene=g, frac_detected=(v > 0).mean(), mean_cp10k=(v / T * 1e4).mean(),
                             pseudobulk_cp10k=v.sum() / T.sum() * 1e4, organ=o, cluster=cl,
                             annotation="NA (not in per_cell_meta)"))
    E = pd.DataFrame(rows)[["organ", "cluster", "annotation", "n_cells", "gene", "frac_detected", "mean_cp10k", "pseudobulk_cp10k"]]

    srows = []
    for (o, cl, smp), g in D.groupby(["organ_code", "Cluster", "sample"]):
        srows.append(dict(organ_code=o, Cluster=cl, sample=smp, n_cells=len(g),
                          FGFR4_pseudobulk_cp10k=g.FGFR4.sum() / g.total.sum() * 1e4,
                          FGFR4_frac=(g.FGFR4 > 0).mean(), pcw=g.pcw.iloc[0]))
    S = pd.DataFrame(srows)
    return E, S


# --- Accessibility against expression ---
def via_tsv(df):
    """Round-trip df through TSV text, as the committed tables were made."""
    return pd.read_csv(io.StringIO(df.to_csv(sep="\t", index=False)), sep="\t")


def num(x):
    try:
        return float(x)
    except ValueError:
        return np.nan


def group_of(c):
    n = c.split(": ", 1)[1]
    if "myogenic progenitor" in n:
        return "PAX3+ myogenic progenitors"
    if "myoblast" in n:
        return "PAX7+ myoblasts"
    if "myocyte" in n:
        return "Myocytes"
    if "CM" in n:
        return "Cardiomyocytes"
    if "fibroblast" in n:
        return "Fibroblasts"
    if "smooth muscle" in n or "pericyte" in n:
        return "Smooth muscle and pericytes"
    return "Other"


def write_accessibility_vs_expression(tr, big, E, S):
    # Signal at the elements and in the local background.
    rows = []
    for _, r in big.iterrows():
        b = pyBigWig.open(str(track_path(r.url)))
        d = dict(organ=r.organ, cluster=r.cluster)
        for k, (s, e) in REG.items():
            d[k + "_max"] = b.stats(CHR, s, e, type="max")[0] or 0.0
            d[k + "_mean"] = b.stats(CHR, s, e, type="mean")[0] or 0.0
        v = np.array([x or 0.0 for x in b.stats(CHR, BG_START, BG_END, type="mean", nBins=BG_BINS)])
        d["bg_median_1kb"] = float(np.median(v))
        d["bg_p99_1kb"] = float(np.quantile(v, 0.99))
        d["E8_mean_pctile_in_2Mb"] = float((v < d["E8_mean"]).mean() * 100)
        b.close()
        rows.append(d)
    sig = via_tsv(pd.DataFrame(rows))

    # narrowPeak calls overlapping each element.
    pk = []
    for _, r in tr[tr.content == "peaks"].iterrows():
        hits = {k: [] for k in REG}
        with gzip.open(track_path(r.url), "rt") as fh:
            for ln in fh:
                if not ln.startswith(CHR + "\t"):
                    continue
                p = ln.rstrip("\n").split("\t")
                a, b_ = int(p[1]), int(p[2])
                for k, (s, e) in REG.items():
                    if b_ > s and a < e:
                        hits[k].append((a, b_, num(p[6]) if len(p) > 6 else np.nan, num(p[8]) if len(p) > 8 else np.nan))
        for k, h in hits.items():
            pk.append(dict(organ=r.organ, cluster=r.cluster, region=k, n_peaks=len(h)))
    pk = via_tsv(pd.DataFrame(pk))

    # ABC loops with an anchor overlapping E8.
    s8, e8 = REG["E8"]
    loops = []
    for _, r in tr[tr.content == "abc_loops"].iterrows():
        with gzip.open(track_path(r.url), "rt") as fh:
            for ln in fh:
                if not ln.startswith(CHR + "\t"):
                    continue
                p = ln.rstrip("\n").split("\t")
                a0, a1 = int(p[1]), int(p[2])
                m = re.match(r"(chr\w+):(\d+)-(\d+),([\d.eE+-]+)", p[3])
                if not m or m.group(1) != CHR:
                    continue
                b0, b1, sc = int(m.group(2)), int(m.group(3)), float(m.group(4))
                if (a1 > s8 and a0 < e8) or (b1 > s8 and b0 < e8):
                    loops.append(dict(organ=r.organ, cluster=r.cluster, a0=a0, a1=a1, b0=b0, b1=b1, score=sc))
    loops = via_tsv(pd.DataFrame(loops).drop_duplicates())

    e8pk = pk[pk.region == "E8"].set_index("cluster").n_peaks
    e7pk = pk[pk.region == "E7"].set_index("cluster").n_peaks
    abc = loops[(loops.a0 == FGFR4_TSS)].groupby("cluster").score.max()   # best ABC score E8 -> FGFR4 TSS anchor
    sig["E8_peak"] = sig.cluster.map(e8pk).fillna(0).astype(int)
    sig["E7_peak"] = sig.cluster.map(e7pk).fillna(0).astype(int)
    sig["ABC_E8_FGFR4"] = sig.cluster.map(abc)
    sig["E8_over_p99"] = sig.E8_max / sig.bg_p99_1kb
    sig["E8_over_prom"] = sig.E8_max / sig.promoter_max
    sig["E7_over_prom"] = sig.E7_max / sig.promoter_max
    sig["E16_over_prom"] = sig.E16_max / sig.promoter_max
    sig["group"] = sig.cluster.map(group_of)

    acc = via_tsv(sig)
    E, S = via_tsv(E), via_tsv(S)
    acc["cid"] = acc.cluster.str.split(":").str[0].str.replace("_c", "_", regex=False)
    f4 = E[E.gene == "FGFR4"].rename(columns={"cluster": "cid"})[["cid", "n_cells", "frac_detected", "pseudobulk_cp10k"]]
    f1 = E[E.gene == "FGFR1"].rename(columns={"cluster": "cid", "pseudobulk_cp10k": "FGFR1_cp10k"})[["cid", "FGFR1_cp10k"]]
    d = acc.merge(f4, on="cid", how="left").merge(f1, on="cid", how="left")
    ccol = [c for c in S.columns if "cluster" in c.lower()][0]
    ncol = [c for c in S.columns if c.lower().startswith("n")][0]
    dom = S.groupby(ccol)[ncol].agg(lambda v: v.max() / v.sum())
    nd = S[S[ncol] >= MIN_DONOR_CELLS].groupby(ccol).size()
    d["top_donor_share"] = d.cid.map(dom)
    d["n_donors_50cells"] = d.cid.map(nd).fillna(0).astype(int)
    d["group"] = d.cluster.map(group_of)
    for k in ("promoter", "E7", "E8", "E16"):
        d[k + "_rel"] = d[k + "_max"] / d.bg_p99_1kb
    d.to_csv(DERIVED / "hdma_FGFR4_E8_accessibility_vs_expression.tsv", sep="\t", index=False)


# --- Per-donor E8 accessibility from fragments ---
def read_tbi(path):
    """Linear index of a tabix .tbi: {contig: virtual offsets per 16-kb interval}."""
    b = gzip.open(path, "rb").read()
    n_ref = struct.unpack_from("<i", b, 4)[0]
    l_nm = struct.unpack_from("<i", b, 32)[0]
    names = b[36:36 + l_nm].split(b"\0")[:-1]
    off = 36 + l_nm
    idx = {}
    for i in range(n_ref):
        n_bin = struct.unpack_from("<i", b, off)[0]
        off += 4
        for _ in range(n_bin):
            n_chunk = struct.unpack_from("<i", b, off + 4)[0]
            off += 8 + 16 * n_chunk
        n_intv = struct.unpack_from("<i", b, off)[0]
        off += 4
        idx[names[i].decode()] = struct.unpack_from(f"<{n_intv}Q", b, off)
        off += 8 * n_intv
    return idx


def fetch_fragment_window(s, urls):
    """Fragments of sample s overlapping chr5:BG_START-BG_END, by byte-range request via the .tbi."""
    out = FRAG / f"{s}.chr5win.tsv"
    if out.exists() and out.stat().st_size > 0:
        return s
    FRAG.mkdir(parents=True, exist_ok=True)
    tbi = FRAG / f"{s}.tbi"
    download(urls[s + ".fragments.tsv.gz.tbi"], tbi)
    io = read_tbi(tbi)[CHR]
    i0 = BG_START >> 14
    while io[i0] == 0:
        i0 += 1
    i1 = min((BG_END >> 14) + 2, len(io) - 1)
    c0, u0, c1 = io[i0] >> 16, io[i0] & 0xFFFF, (io[i1] >> 16) + 70000
    raw = FRAG / f"{s}.bin"
    download(urls[s + ".fragments.tsv.gz"], raw, headers={"Range": f"bytes={c0}-{c1}"})
    data = open(raw, "rb").read()
    os.remove(raw)
    chunks = []
    first = True
    while data:
        d = zlib.decompressobj(31)
        try:
            o = d.decompress(data)
        except zlib.error:
            break
        if not d.eof:
            break
        chunks.append(o[u0:] if first else o)
        first = False
        data = d.unused_data
    txt = b"".join(chunks).decode()
    with open(out, "w") as fh:
        for ln in txt.split("\n"):
            p = ln.split("\t")
            if len(p) >= 4 and p[0] == CHR and int(p[2]) > BG_START and int(p[1]) < BG_END:
                fh.write(ln + "\n")
    return s


def write_by_cluster_donor(urls, meta):
    samples = sorted(k[:-len(".fragments.tsv.gz")] for k in urls if k.endswith(".fragments.tsv.gz"))
    with ThreadPoolExecutor(6) as ex:
        list(ex.map(lambda s: fetch_fragment_window(s, urls), samples))
    rows = []
    for s in samples:
        m = meta[meta["sample"] == s]
        cl = dict(zip(m.bc, m.Cluster))
        ncell = m.Cluster.value_counts().to_dict()
        fr = pd.read_csv(FRAG / f"{s}.chr5win.tsv", sep="\t", header=None, usecols=[1, 2, 3], names=["a", "b", "bc"])
        fr["cl"] = fr.bc.map(cl)
        fr = fr.dropna(subset=["cl"])
        acc = fr.groupby("cl").size().rename("win").to_frame()
        for k, (x0, x1) in REG_FRAG.items():
            acc[k] = fr[(fr.b > x0) & (fr.a < x1)].groupby("cl").size()
        acc = acc.fillna(0)
        info = json.load(open(RNA / f"{s}.info.json"))
        row = int([k for k, v in info["idx"].items() if v == "FGFR4"][0])
        bcs = [x.strip() for x in gzip.open(RNA / f"{s}.barcodes.tsv.gz", "rt")]
        tot = pd.read_csv(RNA / f"{s}.totals.tsv", sep=r"\s+", header=None, names=["col", "tot"])
        tot["cl"] = [cl.get(bcs[c - 1]) for c in tot.col]
        tg = pd.read_csv(RNA / f"{s}.targets.tsv", sep=r"\s+", header=None, names=["row", "col", "v"])
        tg = tg[tg.row == row].copy()
        tg["cl"] = [cl.get(bcs[c - 1]) for c in tg.col]
        umi = tot.dropna(subset=["cl"]).groupby("cl").tot.sum()
        f4 = tg.dropna(subset=["cl"]).groupby("cl").v.sum()
        for c in ncell:
            rows.append(dict(sample=s, cluster=c, n_cells=ncell[c], win_frags=acc.win.get(c, 0),
                             **{k + "_frags": acc[k].get(c, 0) for k in REG_FRAG},
                             FGFR4_umi=f4.get(c, 0), total_umi=umi.get(c, 0)))
    u = pd.DataFrame(rows)
    u["cpm"] = u.FGFR4_umi / u.total_umi * 1e6
    for k in REG_FRAG:
        u[k + "_frac"] = u[k + "_frags"] / u.win_frags * 1000
    u.to_csv(DERIVED / "hdma_FGFR4_E8_by_cluster_donor.tsv", sep="\t", index=False)


# ----------------------------------------------------------------------------
def main():
    for d in (TRACKS, RNA, FRAG):
        d.mkdir(parents=True, exist_ok=True)
    tr = load_hub()
    big = download_tracks(tr)
    write_t1_tables(tr)

    urls = zenodo_files()
    samples = rna_samples(urls)
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(lambda s: extract_rna_sample(s, urls), samples))
    meta = load_cell_meta()
    E, S = expression_tables(samples, meta)
    write_accessibility_vs_expression(tr, big, E, S)
    write_by_cluster_donor(urls, meta)


if __name__ == "__main__":
    main()
