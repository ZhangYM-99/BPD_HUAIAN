# Analysis: 07_cross_omics
# Purpose: download public data
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


from __future__ import annotations
import hashlib
import json
import os
import re
import ssl
import sys
import urllib.request
from pathlib import Path
ROOT = Path(__file__).resolve().parent
DOWNLOADS = ROOT / 'downloads'
DOWNLOADS.mkdir(parents=True, exist_ok=True)
CTX = ssl._create_unverified_context()
GEO_FILES = {'GSE156028': [('matrix', 'GSE156028_series_matrix.txt.gz'), ('suppl', 'GSE156028_NGSCSVBPDwCfirst.csv.gz')], 'GSE149490': [('matrix', 'GSE149490_series_matrix.txt.gz'), ('suppl', 'GSE149490_log2_RMA.txt.gz')], 'GSE125873': [('matrix', 'GSE125873_series_matrix.txt.gz'), ('suppl', 'GSE125873_RAW.tar')], 'GSE32472': [('matrix', 'GSE32472_series_matrix.txt.gz')], 'GSE108754': [('matrix', 'GSE108754_series_matrix.txt.gz')], 'GSE220135': [('matrix', 'GSE220135_series_matrix.txt.gz'), ('suppl', 'GSE220135_RAW.tar')], 'GSE188944': [('matrix', 'GSE188944_series_matrix.txt.gz')], 'GSE302178': [('matrix', 'GSE302178_series_matrix.txt.gz'), ('suppl', 'GSE302178_RawCount.csv.gz')]}
DIRECT_FILES = {'PXD021966_S7_TA_PM_vs_NoPM.xlsx': 'https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0243168.s007', 'serum_proteome_2026_additional_file_2.xlsx': 'https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs12931-026-03920-y/MediaObjects/12931_2026_3920_MOESM2_ESM.xlsx', 'metabolomics_systematic_review_supplement_2.pdf': 'https://pmc.ncbi.nlm.nih.gov/articles/instance/11566045/bin/13052_2024_1812_MOESM2_ESM.pdf'}
PLATFORM_FILES = {'GPL6244': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz', 'GPL13497': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL13nnn/GPL13497/soft/GPL13497_family.soft.gz', 'GPL14951': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL14nnn/GPL14951/soft/GPL14951_family.soft.gz', 'GPL17586': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL17nnn/GPL17586/soft/GPL17586_family.soft.gz'}

def geo_stem(accession: str) -> str:
    return re.sub('\\d{3}$', 'nnn', accession)

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def download(url: str, dest: Path) -> dict:
    if dest.exists() and dest.stat().st_size > 0:
        print(f'reuse {dest.name} ({dest.stat().st_size:,} bytes)', flush=True)
    else:
        print(f'download {dest.name}', flush=True)
        request = urllib.request.Request(url, headers={'User-Agent': 'BPD-cross-omics/1.0'})
        with urllib.request.urlopen(request, context=CTX, timeout=120) as response:
            expected = response.headers.get('Content-Length')
            tmp = dest.with_suffix(dest.suffix + '.part')
            with tmp.open('wb') as fh:
                copied = 0
                while True:
                    block = response.read(1024 * 1024)
                    if not block:
                        break
                    fh.write(block)
                    copied += len(block)
                    if copied and copied % (25 * 1024 * 1024) < 1024 * 1024:
                        print(f'  {copied / 1024 / 1024:.0f} MB', flush=True)
            if expected and copied != int(expected):
                raise IOError(f'size mismatch for {dest.name}: {copied} != {expected}')
            os.replace(tmp, dest)
    return {'file': dest.name, 'url': url, 'bytes': dest.stat().st_size, 'sha256': sha256(dest)}

def main() -> None:
    manifest = []
    for accession, entries in GEO_FILES.items():
        folder = DOWNLOADS / accession
        folder.mkdir(exist_ok=True)
        stem = geo_stem(accession)
        for section, filename in entries:
            url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{stem}/{accession}/{section}/{filename}'
            record = download(url, folder / filename)
            record.update({'accession': accession, 'repository': 'GEO'})
            manifest.append(record)
    for filename, url in DIRECT_FILES.items():
        record = download(url, DOWNLOADS / filename)
        record.update({'accession': 'PXD021966', 'repository': 'PLOS/PRIDE'})
        manifest.append(record)
    platform_dir = DOWNLOADS / 'platform_annotations'
    platform_dir.mkdir(exist_ok=True)
    for accession, url in PLATFORM_FILES.items():
        suffix = '.annot.gz' if '/annot/' in url else '.family.soft.gz'
        record = download(url, platform_dir / f'{accession}{suffix}')
        record.update({'accession': accession, 'repository': 'GEO platform'})
        manifest.append(record)
    (ROOT / 'download_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
    print(f"wrote {ROOT / 'download_manifest.json'}", flush=True)
if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print(f'ERROR: {exc}', file=sys.stderr, flush=True)
        raise
