"""Fgfr4 expression across the mouse limb and heart developmental time course.

ENCODE gene quantifications (TSV, about 9 MB) are streamed and only the Fgfr4
row is kept. Writes ``mouse_expression.tsv`` to ``DERIVED``.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import sys, time, io
import numpy as np, pandas as pd, requests

S = requests.Session(); S.headers.update({'Accept': 'application/json'})
BASE = 'https://www.encodeproject.org/search/'


def ensembl_id():
    """Fgfr4's Ensembl gene id, resolved on each call.

    The UCSC mm10 GENCODE VM11 basic set has one transcript over
    chr13:55,150,000-55,172,000 with name2 Fgfr4, ENSMUST00000005452. Looking it
    up in an ENCODE transcript-quantification file gives ENSMUSG00000005320.
    """
    r = requests.get('https://api.genome.ucsc.edu/getData/track',
                     params=dict(genome='mm10', track='wgEncodeGencodeBasicVM11', chrom='chr13',
                                 start=55_150_000, end=55_172_000), timeout=180).json()
    tx = {g['name'].split('.')[0] for g in r.get('wgEncodeGencodeBasicVM11', [])
          if str(g.get('name2')) == 'Fgfr4'}
    if not tx:
        return []
    url = 'https://www.encodeproject.org/files/ENCFF672RZZ/@@download/ENCFF672RZZ.tsv'
    genes = set()
    with S.get(url, stream=True, timeout=300) as rr:
        rr.raise_for_status()
        hdr = None
        for line in rr.iter_lines(decode_unicode=True):
            if hdr is None:
                hdr = line.split('\t'); continue
            f = line.split('\t')
            if f[0].split('.')[0] in tx:
                genes.add(f[1].split('.')[0])
                if len(genes) >= len(tx):
                    break
    return sorted(genes)


def experiments(term):
    r = S.get(BASE, params=[('type', 'Experiment'), ('status', 'released'), ('assembly', 'mm10'),
                            ('assay_title', 'polyA plus RNA-seq'),
                            ('biosample_ontology.term_name', term),
                            ('replicates.library.biosample.donor.organism.scientific_name',
                             'Mus musculus'),
                            ('limit', '60'), ('format', 'json'),
                            ('field', 'accession'), ('field', 'biosample_summary')], timeout=180)
    return r.json().get('@graph', []) if r.status_code == 200 else []


def quant_files(acc):
    j = S.get(f'https://www.encodeproject.org/experiments/{acc}/?format=json', timeout=180).json()
    out = []
    for f in j.get('files', []):
        if (f.get('status') == 'released' and f.get('assembly') == 'mm10'
                and f.get('output_type') == 'gene quantifications'
                and str(f.get('file_type')) == 'tsv'):
            out.append((f['accession'], f.get('file_size') or 0))
    out.sort(key=lambda z: z[1])            # The smaller file is the RSEM gene table.
    return [a for a, _ in out]


def fgfr4_row(file_acc, targets):
    url = f'https://www.encodeproject.org/files/{file_acc}/@@download/{file_acc}.tsv'
    with S.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        header = None
        for raw in r.iter_lines(decode_unicode=True):
            if raw is None:
                continue
            if header is None:
                header = raw.split('\t')
                continue
            gid = raw.split('\t', 1)[0].split('.')[0]
            if gid in targets:
                vals = dict(zip(header, raw.split('\t')))
                return vals
    return None


if __name__ == '__main__':
    ids = ensembl_id()
    print("Ensembl gene ids at the Fgfr4 locus:", ids, flush=True)
    targets = set(ids)
    if not targets:
        sys.exit("could not resolve an Ensembl id for Fgfr4")

    rows, t0 = [], time.time()
    for term in ['limb', 'heart']:
        for x in experiments(term):
            bs = x.get('biosample_summary', '')
            fs = quant_files(x['accession'])
            if not fs:
                print(f"  {x['accession']} no mm10 gene quantifications", flush=True); continue
            try:
                v = fgfr4_row(fs[0], targets)
            except Exception as ex:
                print(f"  {x['accession']} FAILED {type(ex).__name__}: {ex}", flush=True); continue
            if v is None:
                print(f"  {x['accession']} Fgfr4 row not found in {fs[0]}", flush=True); continue
            tpm = next((float(v[k]) for k in ('TPM', 'pme_TPM') if k in v and v[k] not in ('', 'NA')), np.nan)
            fpkm = next((float(v[k]) for k in ('FPKM', 'pme_FPKM') if k in v and v[k] not in ('', 'NA')), np.nan)
            age = bs.split('(')[-1].rstrip(')')
            rows.append(dict(tissue=term, experiment=x['accession'], file=fs[0], age=age,
                             gene_id=v.get('gene_id', ''), TPM=tpm, FPKM=fpkm, biosample=bs))
            print(f"  {term:6s} {age:10s} {x['accession']}  TPM {tpm:8.3f}  "
                  f"[{time.time()-t0:.0f}s]", flush=True)

    D = pd.DataFrame(rows)
    D.to_csv(f'{DERIVED}/mouse_expression.tsv', sep='\t', index=False)
    print(f"\nsaved mouse_expression.tsv  {D.shape}  in {time.time()-t0:.0f}s", flush=True)
